// Self-test of the REDUCED_COORDINATES solver (zygo/physics/articulated/reduced_articulation.*).
// Console program, public API only. Every check prints its numbers; the verdict lines say PASS / FAIL.
//
//   1. ABA cross-check   joint accelerations against Featherstone's ABA (articulated/aba.*), a completely independent
//                        implementation: validates the mass matrix, gravity, torques and the velocity-product terms
//                        of the reduced solver - and, as a side effect, the ABA itself
//   2. conservation      free-floating tree, internal torques only: momentum and angular momentum must not drift
//                        beyond first-order integration error, hinges must stay exactly closed
//   3. trajectory        fixed-base tree swinging under gravity: reduced vs a well-converged SI run
//   4. limits + servo    limit overshoot and velocity-servo tracking, both solvers
//   5. restore           save / restore a WorldState mid-run: the replay must be bit-identical

#include <zygo/physics/physics.h>
#include "aba.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace zygo;
using namespace zygo::phys;

namespace
{

int g_failures = 0;

void verdict( bool ok, char const* what )
{
  printf( "  %s  %s\n", ok ? "PASS" : "FAIL", what );
  if ( !ok )
    ++g_failures;
}

// ------------------------------------------------------------------------------------------------ test model
// A tree, not a chain: two branches off the root, one skewed hinge axis, and optionally one hinge created
// "backwards" (child as objA) to exercise the sign handling.
struct BoxSpec { double mass_g; Vector3 p1_mm, p2_mm; };

const BoxSpec BOXES[6] =
{
  { 2000, Vector3( -100, -50, -20 ),  Vector3(  100, 50,   20 ) }, // 0 root
  {  300, Vector3(  100, -15, -15 ),  Vector3(  130, 15, -150 ) }, // 1 parent 0
  {  100, Vector3(  100, -10, -150 ), Vector3(  130, 30, -300 ) }, // 2 parent 1
  {   50, Vector3(  105, -10, -300 ), Vector3(  125, 10, -380 ) }, // 3 parent 2
  {  400, Vector3( -100, -10, -10 ),  Vector3( -250, 10,   40 ) }, // 4 parent 0
  {   80, Vector3( -250, -10, -10 ),  Vector3( -400, 10,   10 ) }, // 5 parent 4
};

const int     PARENT   [6] = { -1, 0, 1, 2, 0, 4 };
const Vector3 ANCHOR_MM[6] = { Vector3( 0, 0, 0 ), Vector3( 100, 0, 0 ), Vector3( 115, 0, -150 ), Vector3( 115, 0, -300 ), Vector3( -100, 0, 0 ), Vector3( -250, 0, 0 ) };
const Vector3 AXIS     [6] = { Vector3( 0, 0, 1 ), Vector3( 1, 0, 0 ), Vector3( 0, 1, 0 ),      Vector3( 0, 1, 1 ),      Vector3( 0, 0, 1 ),     Vector3( 1, 1, 0 ) };

class TestTree : public ArticulatedBody
{
public:
  std::vector<RigidBody*>  bodies;
  std::vector<HingeJoint*> joints; // joints[k] connects body k+1 to its parent
  bool reversed_last;

  TestTree( PhysicsWorld* world, bool fixed_base, bool reversed_last_joint )
    : ArticulatedBody( world )
    , reversed_last( reversed_last_joint )
  {
    for ( auto const& b : BOXES )
    {
      RigidBody& rb = createRigidBody( 0x808080 );
      rb.addBoxByDiagonal( b.mass_g, b.p1_mm, b.p2_mm );
      bodies.push_back( &rb );
    }

    rebuildPhysicalParameters_afterAllBodiesCreating();

    if ( fixed_base )
      bodies[0]->makeStatic();

    for ( int i = 1; i < 6; ++i )
    {
      bool const rev = reversed_last_joint && i == 5;
      RigidBody* a = rev ? bodies[i] : bodies[PARENT[i]];
      RigidBody* b = rev ? bodies[PARENT[i]] : bodies[i];
      joints.push_back( &createJoint( a, b, ANCHOR_MM[i], AXIS[i] ) );
    }

    finishInitializing();
    world->addObject( *this );
  }

  // The hinge angle convention of joint k, seen as "child relative to parent": -1 for the reversed joint.
  double sign( int k ) const { return ( reversed_last && k == 4 ) ? -1.0 : 1.0; }

  void addContactSpheres( PhysicsWorld& world )
  {
    world.addContactSphere( *bodies[3], Vector3( 115, 0, -380 ), 15 );
    world.addContactSphere( *bodies[5], Vector3( -400, 0, 0 ), 15 );
  }
};

void totals( TestTree const& t, Vector3& P, Vector3& L, double& E )
{
  Vector3 com( 0, 0, 0 );
  double m = 0;

  for ( auto* b : t.bodies )
  {
    com += b->centerOfMassPos() * b->getMass();
    m += b->getMass();
  }

  t.calcMainPhysicalParameters( com / m, P, L, E );
}

double maxAnchorError( TestTree const& t )
{
  double e = 0;
  for ( auto* h : t.joints )
    e = std::max( e, ( h->worldAnchorA() - h->worldAnchorB() ).length() );
  return e;
}

// ------------------------------------------------------------------------------------------------ 1. ABA
void testAba( bool reversed )
{
  printf( "\n[1] ABA cross-check%s\n", reversed ? ", with a reversed hinge" : "" );

  PhysicsWorld world( nullptr );
  world.settings.gravity.enabled = true;
  world.settings.step.solver = SolverType::REDUCED_COORDINATES;
  world.setSubsteps( 1 );

  TestTree tree( &world, true, reversed );

  // ABA model at the DESIGN pose: every body frame is world-aligned, with its origin on its hinge anchor.
  std::vector<Vector3> com_design;
  for ( auto* b : tree.bodies )
    com_design.push_back( b->centerOfMassPos() );

  AbaModel model( false );
  std::vector<Vector3> origin( 6 );

  for ( int i = 0; i < 6; ++i )
  {
    BoxSpec const& bs = BOXES[i];
    Vector3 const size = ( bs.p2_mm - bs.p1_mm ) / 1000.0;
    Mat3 const inertia = Mat3::inertiaBox( bs.mass_g / 1000.0, std::fabs( size.x ), std::fabs( size.y ), std::fabs( size.z ) );

    if ( i == 0 )
    {
      origin[0] = com_design[0];
      model.addBody( -1, SpatialTransform::identity(), AXIS[0], bs.mass_g / 1000.0, Vector3( 0, 0, 0 ), inertia );
      continue;
    }

    origin[i] = ANCHOR_MM[i] / 1000.0;
    SpatialTransform const x( Mat3::identity(), origin[i] - origin[PARENT[i]] );

    model.addBody( PARENT[i], x, Vector3::safeNormalized( AXIS[i] ), bs.mass_g / 1000.0, com_design[i] - origin[i], inertia );
  }

  // Swing it into a general configuration with nonzero speeds.
  for ( int k = 0; k < 5; ++k ) tree.joints[k]->setMotorTorque( 0.3 * ( k % 2 ? 1 : -1 ) );
  for ( int s = 0; s < 300; ++s ) world.processTick( 0.001 );
  for ( int k = 0; k < 5; ++k ) tree.joints[k]->setMotorTorque( 0.17 * ( k + 1 ) * ( k % 2 ? -1 : 1 ) );

  AbaState st;
  st.resize( model );
  std::vector<double> tau( 5 );

  for ( int k = 0; k < 5; ++k )
  {
    st.q [k] = tree.sign( k ) * tree.joints[k]->currentHingeAngle();
    st.qd[k] = tree.sign( k ) * tree.joints[k]->curAngleVelocity();
    tau[k]   = tree.sign( k ) * 0.17 * ( k + 1 ) * ( k % 2 ? -1 : 1 );
  }

  // The reduced solver's own acceleration: prepare() writes u + h M^-1 F into the bodies.
  const double h = 1e-7;
  std::vector<double> rate_before( 5 );
  for ( int k = 0; k < 5; ++k ) rate_before[k] = tree.joints[k]->curAngleVelocity();

  bool const has_model = tree.hasReducedModel();
  verdict( has_model, "the tree is accepted by ReducedArticulation::build()" );
  if ( !has_model )
    return;

  tree.reducedPrepare( world.settings, h );

  AbaSolver aba;
  aba.prepare( model );
  aba.clearExternalForces();
  aba.addGravity( model, st, world.settings.gravity.g );
  bool const ok = aba.forwardDynamics( model, st, tau.data() );

  double max_rel = 0;
  printf( "  qdd reduced: " );
  for ( int k = 0; k < 5; ++k ) printf( "%12.5f ", tree.sign( k ) * ( tree.joints[k]->curAngleVelocity() - rate_before[k] ) / h );
  printf( "\n  qdd ABA    : " );
  for ( int k = 0; k < 5; ++k )
  {
    double const mine = tree.sign( k ) * ( tree.joints[k]->curAngleVelocity() - rate_before[k] ) / h;
    double const ref  = aba.jointAcceleration()[k];
    printf( "%12.5f ", ref );
    max_rel = std::max( max_rel, std::fabs( mine - ref ) / std::max( 1.0, std::fabs( ref ) ) );
  }
  printf( "\n  max relative difference %.2e (the finite difference with h = 1e-7 limits it to ~1e-8)\n", max_rel );

  verdict( ok && max_rel < 1e-6, "reduced joint accelerations == ABA" );

  std::vector<double> tau_back( 5 );
  aba.inverseDynamics( model, st, aba.jointAcceleration(), SpatialVector(), tau_back.data(), nullptr );
  double tb = 0;
  for ( int k = 0; k < 5; ++k ) tb = std::max( tb, std::fabs( tau_back[k] - tau[k] ) );
  printf( "  ABA: RNEA( FD( tau ) ) - tau = %.2e N*m\n", tb );
  verdict( tb < 1e-9, "ABA forward and inverse dynamics agree" );
}

// ------------------------------------------------------------------------------------------------ 2. conservation
void testConservation( int substeps )
{
  printf( "\n[2] conservation, free floating, internal torques, dt = 1 ms, %d substep(s)\n", substeps );

  PhysicsWorld world( nullptr );
  world.settings.gravity.enabled = false;
  world.settings.step.solver = SolverType::REDUCED_COORDINATES;
  world.setSubsteps( substeps );
  world.setVelocityIterations( 10 );

  TestTree tree( &world, false, true );

  const double torques[5] = { 0.03, -0.015, 0.0025, 0.04, 0.005 };

  Vector3 P0, L0;
  double E0 = 0, E_after = 0, max_dP = 0, max_dL = 0, max_dE = 0, max_anchor = 0;

  for ( int s = 0; s < 3000; ++s )
  {
    for ( int k = 0; k < 5; ++k )
    {
      if ( s < 200 ) tree.joints[k]->setMotorTorque( torques[k] );
      else if ( s == 200 ) tree.joints[k]->disableMotor();
    }

    world.processTick( 0.001 );

    Vector3 P, L;
    double E;
    totals( tree, P, L, E );

    if ( s == 0 ) { P0 = P; L0 = L; E0 = E; }
    if ( s == 200 ) E_after = E;

    max_dP = std::max( max_dP, ( P - P0 ).length() );
    max_dL = std::max( max_dL, ( L - L0 ).length() );
    if ( s > 200 ) max_dE = std::max( max_dE, std::fabs( E - E_after ) );
    max_anchor = std::max( max_anchor, maxAnchorError( tree ) );
  }

  printf( "  max |dP| = %.2e kg*m/s   max |dL| = %.2e kg*m^2/s   max |dE|/E = %.2e   max hinge gap = %.1e m   (E = %.3f J)\n",
    max_dP, max_dL, max_dE / E_after, max_anchor, E_after );

  // First-order integrator: the drift halves with the step. The bounds are for this specific test.
  verdict( max_anchor < 1e-12, "hinges exactly closed" );
  verdict( max_dP < 2e-3 / substeps && max_dL < 4e-4 / substeps, "momentum drift within first-order integration error" );
}

// ------------------------------------------------------------------------------------------------ 3. trajectory
void testTrajectory()
{
  printf( "\n[3] trajectory, fixed-base tree swinging under gravity, dt = 1 ms\n" );

  auto run = []( SolverType type, int substeps, int iterations, std::vector<std::vector<double>>& out )
  {
    PhysicsWorld world( nullptr );
    world.settings.gravity.enabled = true;
    world.settings.step.solver = type;
    world.settings.step.velocity_early_out = false;
    world.setSubsteps( substeps );
    world.setVelocityIterations( iterations );

    TestTree tree( &world, true, true );

    for ( int s = 0; s <= 300; ++s )
    {
      if ( s % 50 == 0 )
      {
        std::vector<double> q;
        for ( auto* j : tree.joints ) q.push_back( j->currentHingeAngle() );
        out.push_back( q );
      }
      world.processTick( 0.001 );
    }
  };

  std::vector<std::vector<double>> si, rc;
  run( SolverType::SEQUENTIAL_IMPULSES, 20, 300, si );
  run( SolverType::REDUCED_COORDINATES, 20, 10, rc );

  double worst = 0;
  for ( size_t i = 0; i < si.size(); ++i )
  {
    double d = 0;
    for ( size_t k = 0; k < si[i].size(); ++k ) d = std::max( d, std::fabs( si[i][k] - rc[i][k] ) );
    worst = std::max( worst, d );
    printf( "  t = %.2f s   max |q_SI - q_reduced| = %.2e rad\n", i * 0.05, d );
  }

  verdict( worst < 5e-3, "reduced follows a converged SI run" );
}

// ------------------------------------------------------------------------------------------------ 4. limits and the velocity servo
void testLimitsAndServo( SolverType type )
{
  bool const reduced = ( type == SolverType::REDUCED_COORDINATES );
  printf( "\n[4] limits +-30 deg and a velocity servo, %s\n", reduced ? "REDUCED_COORDINATES 2 x 20" : "SEQUENTIAL_IMPULSES 2 x 100" );

  PhysicsWorld world( nullptr );
  world.settings.gravity.enabled = true;
  world.settings.step.solver = type;
  world.setSubsteps( 2 );
  world.setVelocityIterations( reduced ? 20 : 100 );

  TestTree tree( &world, true, true );
  for ( auto* j : tree.joints ) j->enableAngleLimit( JointLimits( -30, 30 ) );

  double worst = 0, rate_err = 0;

  for ( int s = 0; s < 2000; ++s )
  {
    double const target = ( s < 1000 ) ? 0.5 : -0.5;
    tree.joints[0]->setMotorVelocity( target, 50.0 );
    for ( int k = 1; k < 5; ++k ) tree.joints[k]->setMotorTorque( ( s / 400 ) % 2 ? 0.4 : -0.4 );

    world.processTick( 0.005 );

    for ( int k = 1; k < 5; ++k )
    {
      double const a = RAD2DEG( tree.joints[k]->currentHingeAngle() );
      worst = std::max( worst, std::max( a - 30.0, -30.0 - a ) );
    }

    double const a0 = RAD2DEG( tree.joints[0]->currentHingeAngle() );
    if ( std::fabs( a0 ) < 25 && s % 1000 > 20 )
      rate_err = std::max( rate_err, std::fabs( tree.joints[0]->curAngleVelocity() - target ) );
  }

  printf( "  worst limit overshoot %.3f deg, velocity servo max error %.2e rad/s\n", worst, rate_err );

  if ( reduced )
    verdict( worst < 0.1 && rate_err < 1e-2, "limits hold and the servo tracks" );
}

// ------------------------------------------------------------------------------------------------ 5. restore
void testRestore( SolverType type )
{
  bool const reduced = ( type == SolverType::REDUCED_COORDINATES );
  printf( "\n[5] save / restore mid-run, %s, contacts and all three motor modes\n", reduced ? "REDUCED_COORDINATES" : "SEQUENTIAL_IMPULSES" );

  FlatGround ground( -0.40 );
  PhysicsWorld world( &ground );
  world.settings.gravity.enabled = true;
  world.settings.step.solver = type;
  world.setSubsteps( 2 );
  world.setVelocityIterations( 20 );

  TestTree tree( &world, false, true );
  tree.addContactSpheres( world );

  auto drive = [&]( int s )
  {
    tree.joints[0]->setMotorPosition( 0.3 * std::sin( s * 0.01 ), 5, 5 );
    tree.joints[1]->setMotorVelocity( std::cos( s * 0.013 ), 2 );
    tree.joints[3]->setMotorTorque( 0.2 * std::sin( s * 0.02 ) );
  };

  for ( int s = 0; s < 400; ++s ) { drive( s ); world.processTick( 0.005 ); }

  WorldState snapshot;
  world.saveState( snapshot );

  std::vector<Vector3> first;
  for ( int s = 400; s < 800; ++s ) { drive( s ); world.processTick( 0.005 ); first.push_back( tree.bodies[3]->centerOfMassPos() ); }

  world.restoreState( snapshot );

  double d = 0;
  for ( int s = 400; s < 800; ++s ) { drive( s ); world.processTick( 0.005 ); d = std::max( d, ( tree.bodies[3]->centerOfMassPos() - first[s - 400] ).length() ); }

  printf( "  max |position difference| of the replay: %.3e m\n", d );
  verdict( d == 0.0, "the replay is bit-identical" );
}

} // namespace


int testSolver()
{
  testAba( false );
  testAba( true );
  testConservation( 1 );
  testConservation( 4 );
  testTrajectory();
  testLimitsAndServo( SolverType::SEQUENTIAL_IMPULSES );
  testLimitsAndServo( SolverType::REDUCED_COORDINATES );
  testRestore( SolverType::SEQUENTIAL_IMPULSES );
  testRestore( SolverType::REDUCED_COORDINATES );

  printf( "\n%s: %d failure(s)\n", g_failures ? "FAILED" : "ALL PASSED", g_failures );
  return g_failures ? 1 : 0;
}
