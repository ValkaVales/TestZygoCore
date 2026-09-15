// Headless benchmark of the simulated robot dog: time per frame and what the solver does to the gait.
//
// No graphics, no controller tricks: RobotDogSim on FlatGround, the gait generator driving it, world.processTick() every frame.
// Statistics are collected after a warm-up (-t0), so the initial drop onto the floor does not pollute them.
//
//   walk_benchmark -solver si -s 2 -i 100            the current default solver
//   walk_benchmark -solver rc -s 2 -i 20             REDUCED_COORDINATES
//   walk_benchmark -solver si -s 2 -i 20 -nowarm     SI without the servo warm start (the old behaviour)
//
// Options:
//   -solver si|rc   -s substeps   -i max velocity iterations   -p position iterations   -noearly
//   -dt seconds (0.005)   -T seconds (20)   -t0 warm-up seconds (3)   -g walk1|walk2|walk3|trot|crawl1|gallop   -jump
//   -nowarm         JointSettings::motor_warm_starting = false
//
// Output, one line:
//   ms/frame     physics only (processTick), mean over the whole run
//   height       mean trunk center-of-mass height, and its minimum - sag shows up here first
//   slip         horizontal travel of feet whose sphere is within 2 mm of the ground, mm per second
//                (not zero even when converged: it also catches the frames around touchdown and lift-off)
//   jitter z     RMS of trunk height minus its 45 ms moving average, micrometres - the "trembling" you see
//   jitter w     the same for the trunk angular velocity, rad/s
//   joint acc    RMS angular acceleration of the actual joint angles (abduction, hip, knee), rad/s^2,
//                next to the same number for the COMMANDED angles: actual above commanded = the solver adds tremble
//   hinge gap    max distance between the two anchors of any hinge, mm (always 0 for REDUCED_COORDINATES)

#include "walk_benchmark.h"
#include <zygo/physics/physics.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using namespace zygo;

namespace
{

// PhysicsWorld::draw() reports every contact sphere through the drawer - the cheapest way to see where the feet really are.
struct FootCapture : phys::IPhysicsDrawer
{
  mutable std::vector<Vector3> pos;
  void sphere( Vector3 const& c, double, uint ) const override { pos.push_back( c ); }
};

DogGaitType parseGait( char const* s )
{
  if ( !strcmp( s, "walk2" ) )  return DogGaitType::WALK2;
  if ( !strcmp( s, "walk3" ) )  return DogGaitType::WALK3;
  if ( !strcmp( s, "trot" ) )   return DogGaitType::TROT;
  if ( !strcmp( s, "crawl1" ) ) return DogGaitType::CRAWL1;
  if ( !strcmp( s, "gallop" ) ) return DogGaitType::GALLOP;
  return DogGaitType::WALK1;
}

} // namespace


int testRobotDogWalk( TestRobotDogWalk_Params const& params )
{
  phys::FlatGround ground( 0.0 );
  phys::PhysicsWorld world( &ground );

  world.setGravity( Vector3( 0, 0, -9.81 ) );
  world.setSubsteps( params.substeps );
  world.setVelocityIterations( params.iterations );
  world.setPositionIterations( params.position_iterations );
  world.settings.step.velocity_early_out  = params.early_out;
  world.settings.step.solver              = params.reduced ? phys::SolverType::REDUCED_COORDINATES : phys::SolverType::SEQUENTIAL_IMPULSES;
  world.settings.joints.motor_warm_starting = params.warm;

  RobotDogConfig cfg;
  RobotDogSim dog( &world, cfg, params.jump ? RobotMovingMode::SIMPLE_JUMPING : RobotMovingMode::PHASE_BASED_PARAMETRIC, true );
  dog.init();
  dog.controller().setGaitTypeHard( params.gait );

  const DogLegId legs[4] = { DogLegId::FrontLeft, DogLegId::FrontRight, DogLegId::RearLeft, DogLegId::RearRight };
  const double foot_r = cfg.foot_radius_mm / MILLIMETERS_IN_METER;

  const int frames = (int)std::lround( params.T / params.dt );
  const int f0     = (int)std::lround( params.t0 / params.dt );

  std::vector<std::vector<double>> hist_q, hist_dest;
  std::vector<Vector3> hist_pos, hist_w;
  std::vector<Vector3> prev_feet;

  double slip_mm = 0.0, max_gap = 0.0, min_h = 1e9, max_h = 0.0;
  double phys_s = 0.0;
  int    done = 0;
  bool   fell = false;
  double fell_t = 0.0;

  for ( int f = 0; f < frames; ++f )
  {
    dog.updateController( (Real)params.dt );

    auto const t1 = std::chrono::steady_clock::now();
    world.processTick( params.dt );
    phys_s += std::chrono::duration<double>( std::chrono::steady_clock::now() - t1 ).count();
    done = f + 1;

    phys::RigidBody const& trunk = dog.trunk();
    Vector3 const up = trunk.localDirToWorld( Vector3( 0, 0, 1 ) );

    if ( dog.controller().isFaulted() || !std::isfinite( trunk.centerOfMassPos().z )
      || ( !params.jump && ( trunk.centerOfMassPos().z < 0.15 || up.z < 0.5 ) ) )
    {
      fell = true;
      fell_t = f * params.dt;
      break;
    }

    FootCapture feet;
    world.draw( feet );

    if ( f < f0 )
    {
      prev_feet = feet.pos;
      continue;
    }

    std::vector<double> q( 12 ), dest( 12 );

    for ( int l = 0; l < 4; ++l )
    {
      LegActuators& m = const_cast<RobotDog_Leg&>( dog.legOf( legs[l] ) ).motors();
      MotorJointController* mc[3] = { &m.abduction(), &m.hip(), &m.knee() };

      for ( int j = 0; j < 3; ++j )
      {
        q   [l * 3 + j] = mc[j]->curPosRad();
        dest[l * 3 + j] = mc[j]->destPosRad();

        phys::HingeJoint const& h = mc[j]->hinge();
        max_gap = std::max( max_gap, ( h.worldAnchorA() - h.worldAnchorB() ).length() );
      }
    }

    if ( prev_feet.size() == feet.pos.size() )
    {
      for ( size_t k = 0; k < feet.pos.size(); ++k )
      {
        if ( feet.pos[k].z - foot_r < 0.002 && prev_feet[k].z - foot_r < 0.002 )
        {
          double const dx = feet.pos[k].x - prev_feet[k].x;
          double const dy = feet.pos[k].y - prev_feet[k].y;
          slip_mm += std::sqrt( dx * dx + dy * dy ) * 1000.0;
        }
      }
    }
    prev_feet = feet.pos;

    hist_q   .push_back( q );
    hist_dest.push_back( dest );
    hist_pos .push_back( trunk.centerOfMassPos() );
    hist_w   .push_back( trunk.angularSpeed() );

    min_h = std::min( min_h, trunk.centerOfMassPos().z );
    max_h = std::max( max_h, trunk.centerOfMassPos().z );
  }

  // ---- statistics
  size_t const n = hist_pos.size();
  double const duration = std::max( 1e-9, n * params.dt );

  double h_mean = 0.0;
  for ( auto const& p : hist_pos ) h_mean += p.z;
  h_mean /= std::max<size_t>( n, 1 );

  double acc_act[3] = { 0, 0, 0 }, acc_cmd[3] = { 0, 0, 0 };
  long acc_n = 0;

  double dt2 = sqr( params.dt );

  for ( size_t t = 1; t + 1 < n; ++t, ++acc_n )
  {
    for ( int j = 0; j < 12; ++j )
    {
      double const aa = ( hist_q   [t + 1][j] - 2 * hist_q   [t][j] + hist_q   [t - 1][j] ) / dt2;
      double const ac = ( hist_dest[t + 1][j] - 2 * hist_dest[t][j] + hist_dest[t - 1][j] ) / dt2;
      acc_act[j % 3] += aa * aa;
      acc_cmd[j % 3] += ac * ac;
    }
  }

  for ( int k = 0; k < 3; ++k )
  {
    acc_act[k] = std::sqrt( acc_act[k] / std::max( 1L, acc_n * 4 ) );
    acc_cmd[k] = std::sqrt( acc_cmd[k] / std::max( 1L, acc_n * 4 ) );
  }

  const int H = 4; // 9-frame window
  double jit_w = 0.0, jit_z = 0.0;
  long jit_n = 0;

  for ( size_t t = H; t + H < n; ++t, ++jit_n )
  {
    Vector3 w_avg( 0, 0, 0 );
    double z_avg = 0.0;

    for ( int k = -H; k <= H; ++k )
    {
      w_avg += hist_w[t + k];
      z_avg += hist_pos[t + k].z;
    }

    w_avg = w_avg / ( 2.0 * H + 1 );
    z_avg /= ( 2 * H + 1 );

    jit_w += ( hist_w[t] - w_avg ).lengthSqr();
    jit_z += ( hist_pos[t].z - z_avg ) * ( hist_pos[t].z - z_avg );
  }

  jit_w = std::sqrt( jit_w / std::max( 1L, jit_n ) );
  jit_z = std::sqrt( jit_z / std::max( 1L, jit_n ) ) * 1e6;

  printf( "%s %dx%d%s%s dt=%.4f | %.3f ms/frame | %s | height %.1f mm (min %.1f, max %.1f) | slip %.0f mm/s | jitter z %.0f um, w %.3f rad/s"
          " | joint acc %.0f,%.0f,%.0f (commanded %.0f,%.0f,%.0f) | hinge gap %.2f mm | avg velocity iterations %.1f\n",
      params.reduced ? "REDUCED" : "SI",
      params.substeps,
      params.iterations,
      params.early_out ? "" : " noearly",
      params.warm ? "" : " nowarm",
      params.dt,

      1000.0 * phys_s / std::max( 1, done ),
      fell ? ( std::string( "FELL at " ) + std::to_string( fell_t ) + " s" ).c_str() : "ok",
      h_mean * 1000, min_h * 1000, max_h * 1000, slip_mm / duration, jit_z, jit_w,
      acc_act[0], acc_act[1], acc_act[2], acc_cmd[0], acc_cmd[1], acc_cmd[2],
      max_gap * 1000, world.velocitySolverStatistics().averageIterationsCount()
    );

  return fell ? 1 : 0;
}
