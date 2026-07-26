#include "test_terrain.h"
#include "../common_test_helpers.h"
#include <zygo/math/vector/vec3.h>
#include <zygo/physics/world/physics_world.h>

using namespace phys;


// =====================================================================================
// 3. A body resting on the ground.
//
// The three ways a contact solver goes wrong at rest: it sinks (bias too weak), it
// buzzes (bias too strong / restitution leaking in), or it creeps sideways (friction
// not holding).
// =====================================================================================

void testRestingOnGround()
{
  section( "3) resting on the ground: no sinking, no bouncing, no creeping" );

  FlatGround ground( 0.0 );
  PhysicsWorld world( &ground );
  world.settings.gravity.enabled = true;

  Rig rig( &world );
  RigidBody & b = rig.createRigidBody( 0 );

  // 1 kg, 100 mm cube, sitting 150 mm up so it drops a little first.
  b.addBoxByDiagonal( 1000, Vector3( -50, -50, 150 ), Vector3( 50, 50, 250 ) );
  rig.build();
  rig.done();
  world.addObject( rig );

  double const foot_r = 0.010;
  world.addContactSphere( b, Vector3( -40, -40, 160 ), 10 );
  world.addContactSphere( b, Vector3(  40, -40, 160 ), 10 );
  world.addContactSphere( b, Vector3( -40,  40, 160 ), 10 );
  world.addContactSphere( b, Vector3(  40,  40, 160 ), 10 );

  // At rest the sphere centers sit exactly one radius above the ground, and the body
  // center of mass is 40 mm above them (com at 200 mm, spheres at 160 mm).
  double const expected_z = foot_r + 0.040;

  for ( int s = 0; s < 200; ++s )
    world.processTick( 0.01 );

  double lowest_z  = 1e9;
  double highest_z = -1e9;
  double worst_v   = 0.0;
  Vector3 start_xy = b.centerOfMassPos();

  for ( int s = 0; s < 400; ++s )
  {
    world.processTick( 0.01 );

    double z = (double)b.centerOfMassPos().z;
    lowest_z  = std::min( lowest_z,  (double)z );
    highest_z = std::max( highest_z, (double)z );
    worst_v   = std::max( worst_v, (double)b.linearSpeed().length() );
  }

  double sink_mm   = ( expected_z - lowest_z  ) * 1000.0;
  double bounce_mm = ( highest_z  - expected_z ) * 1000.0;
  double creep_mm  = ( Vector3( b.centerOfMassPos().x - start_xy.x,
    b.centerOfMassPos().y - start_xy.y, 0.0 ) ).length() * 1000.0;

  printf( "     rest height %.6f m (expected %.6f)\n", lowest_z, expected_z );
  printf( "     sink %.4f mm, bounce %.4f mm, lateral creep %.4f mm, peak speed %.3e m/s\n",
    sink_mm, bounce_mm, creep_mm, worst_v );

  check( sink_mm   < 0.5,  "does not sink more than 0.5 mm below the surface" );
  check( bounce_mm < 0.1,  "does not bounce back up" );
  check( creep_mm  < 0.5,  "does not creep sideways" );
  check( worst_v   < 0.01, "velocity stays at rest (no buzzing)" );
  check( world.activeContactsCount() == 4, "all four feet stay in contact" );
}


// =====================================================================================
// 4. Speculative contacts.
// =====================================================================================

// Drops a single sphere-footed body from `drop_h` and reports the deepest penetration.
double maxPenetrationOnLanding( bool speculative, double drop_h, double & impact_speed )
{
  FlatGround ground( 0.0 );
  PhysicsWorld world( &ground );
  world.settings.gravity.enabled = true;
  world.settings.contacts.speculative_contacts = speculative;

  Rig rig( &world );
  RigidBody & b = rig.createRigidBody( 0 );

  double const start_mm = drop_h * 1000.0;
  b.addBoxByDiagonal( 4000, Vector3( -50, -50, start_mm ), Vector3( 50, 50, start_mm + 100 ) );
  rig.build();
  rig.done();
  world.addObject( rig );

  double const r_mm = 30.0;
  world.addContactSphere( b, Vector3( 0, 0, start_mm ), r_mm );

  double const r  = r_mm / 1000.0;
  double worst_pen = 0.0;
  impact_speed = 0.0;

  for ( int s = 0; s < 300; ++s )
  {
    double v_before = b.linearSpeed().z;

    world.processTick( 0.01 );

    // Sphere center is 0 mm above the body's lower face; body com is 50 mm above it.
    double sphere_center_z = b.centerOfMassPos().z - 0.050;
    double pen = r - sphere_center_z; // > 0 => the sphere is inside the ground

    if ( pen > worst_pen )
    {
      worst_pen = pen;
      if ( impact_speed == 0.0 ) impact_speed = -v_before;
    }
  }

  return worst_pen;
}

void testSpeculativeContacts()
{
  section( "4) speculative contacts" );

  double v_off = 0.0, v_on = 0.0;
  double pen_off = maxPenetrationOnLanding( false, 0.25, v_off );
  double pen_on  = maxPenetrationOnLanding( true,  0.25, v_on  );

  printf( "     landing at ~%.2f m/s\n", std::max( v_off, v_on ) );
  printf( "     max penetration: speculative OFF %.3f mm, ON %.3f mm\n",
    pen_off * 1000.0, pen_on * 1000.0 );

  check( pen_on < pen_off, "speculative contacts reduce the landing penetration" );
  check( pen_on < 1.0e-3,  "the foot ends up within 1 mm of the surface, not inside it" );

  // It must not act as an invisible wall: a slow approach must still reach the ground.
  {
    FlatGround ground( 0.0 );
    PhysicsWorld world( &ground );
    world.settings.gravity.enabled = true;

    Rig rig( &world );
    RigidBody & b = rig.createRigidBody( 0 );
    b.addBoxByDiagonal( 1000, Vector3( -50, -50, 100 ), Vector3( 50, 50, 200 ) );
    rig.build();
    rig.done();
    world.addObject( rig );
    world.addContactSphere( b, Vector3( 0, 0, 100 ), 30 );

    for ( int s = 0; s < 400; ++s )
      world.processTick( 0.01 );

    double sphere_center_z = b.centerOfMassPos().z - 0.050;
    double gap_mm = ( sphere_center_z - 0.030 ) * 1000.0;

    printf( "     settled gap above the ground: %.4f mm\n", gap_mm );
    check( std::abs( gap_mm ) < 0.5, "a speculative contact is not an invisible wall" );
  }
}


// =====================================================================================
// 5. Torsional (spin) friction.
// =====================================================================================

double yawAfterSpin( double spin_mu )
{
  FlatGround ground( 0.0 );
  PhysicsWorld world( &ground );
  world.settings.gravity.enabled = true;
  world.settings.contacts.spin_friction_mu = spin_mu;

  Rig rig( &world );
  RigidBody & b = rig.createRigidBody( 0 );

  // A body standing on ONE central foot: the two tangential friction rows produce no
  // yaw resistance at all there, so whatever stops the spin is the torsional row.
  b.addBoxByDiagonal( 2000, Vector3( -60, -60, 40 ), Vector3( 60, 60, 140 ) );
  rig.build();
  rig.done();
  world.addObject( rig );
  world.addContactSphere( b, Vector3( 0, 0, 30 ), 30 );

  for ( int s = 0; s < 100; ++s )   // settle
    world.processTick( 0.01 );

  b.addAngularSpeed( Vector3( 0.0, 0.0, 3.0 ) ); // 3 rad/s of yaw

  double total_yaw = 0.0;

  for ( int s = 0; s < 300; ++s )
  {
    world.processTick( 0.01 );
    total_yaw += b.angularSpeed().z * 0.01;
  }

  return total_yaw;
}

void testSpinFriction()
{
  section( "5) torsional (spin) friction" );

  double yaw_off = yawAfterSpin( 0.0 );
  double yaw_on  = yawAfterSpin( 0.35 );

  printf( "     yaw accumulated over 3 s after a 3 rad/s kick:\n" );
  printf( "       spin friction OFF: %8.3f rad  (%7.1f deg)\n", yaw_off, RAD2DEG( yaw_off ) );
  printf( "       spin friction ON : %8.3f rad  (%7.1f deg)\n", yaw_on,  RAD2DEG( yaw_on  ) );

  check( std::abs( yaw_off ) > 5.0, "without it the foot spins essentially forever" );
  check( std::abs( yaw_on ) < std::abs( yaw_off ) * 0.5, "torsional friction kills most of the spin" );

  // It must not lock the foot: a real torque still turns it.
  {
    FlatGround ground( 0.0 );
    PhysicsWorld world( &ground );
    world.settings.gravity.enabled = true;

    Rig rig( &world );
    RigidBody & b = rig.createRigidBody( 0 );
    b.addBoxByDiagonal( 2000, Vector3( -60, -60, 40 ), Vector3( 60, 60, 140 ) );
    rig.build();
    rig.done();
    world.addObject( rig );
    world.addContactSphere( b, Vector3( 0, 0, 30 ), 30 );

    for ( int s = 0; s < 100; ++s ) world.processTick( 0.01 );

    double yaw = 0.0;
    for ( int s = 0; s < 200; ++s )
    {
      b.applyAngularImpulse( Vector3( 0, 0, 0.02 ) ); // a steady drive torque
      world.processTick( 0.01 );
      yaw += b.angularSpeed().z * 0.01;
    }

    printf( "     driven yaw under a steady torque: %.3f rad\n", yaw );
    check( yaw > 0.1, "a driven foot can still be turned (the clamp is not a weld)" );
  }
}


// =====================================================================================
// 6. Sleeping.
// =====================================================================================

void testSleep()
{
  section( "6) sleeping" );

  FlatGround ground( 0.0 );
  PhysicsWorld world( &ground );
  world.settings.gravity.enabled = true;
  world.settings.sleep.enabled = true;
  world.settings.sleep.time_to_sleep = 0.5;

  Rig rig( &world );
  RigidBody & base = rig.createRigidBody( 0 );
  RigidBody & arm  = rig.createRigidBody( 0 );

  base.addBoxByDiagonal( 3000, Vector3( -80, -80, 100 ), Vector3( 80, 80, 200 ) );
  arm .addCapsuleBySegment( 300, Vector3( 0, 0, 150 ), Vector3( 120, 0, 150 ), 30 );
  rig.build();

  HingeJoint & j = rig.createJoint( &base, &arm, Vector3( 0, 0, 150 ), Vector3( 0, 1, 0 ) );
  rig.done();
  world.addObject( rig );

  world.addContactSphere( base, Vector3( -60, -60, 110 ), 10 );
  world.addContactSphere( base, Vector3(  60, -60, 110 ), 10 );
  world.addContactSphere( base, Vector3( -60,  60, 110 ), 10 );
  world.addContactSphere( base, Vector3(  60,  60, 110 ), 10 );

  j.setMotorPosition( 0.0, 20.0, DEG2RAD( 300.0 ) );

  check( !rig.isSleeping(), "starts awake" );

  int steps_to_sleep = -1;
  for ( int s = 0; s < 600; ++s )
  {
    world.processTick( 0.01 );
    if ( rig.isSleeping() ) { steps_to_sleep = s; break; }
  }

  printf( "     fell asleep after %d steps (%.2f s)\n", steps_to_sleep, steps_to_sleep * 0.01 );
  check( steps_to_sleep > 0, "a settled assembly falls asleep" );

  // While asleep it must cost nothing and must not drift.
  Vector3 pos_asleep = base.centerOfMassPos();

  long long t0 = world.totalCalcTime();
  for ( int s = 0; s < 300; ++s ) world.processTick( 0.01 );
  long long sleeping_us = world.totalCalcTime() - t0;

  check( rig.isSleeping(), "stays asleep with nothing acting on it" );
  check( ( base.centerOfMassPos() - pos_asleep ).length() < 1e-12, "does not drift while asleep" );
  check( base.linearSpeed().lengthSqr() == 0.0, "velocities are zeroed on sleep" );

  // A motor command must wake it up - otherwise a sleeping robot ignores its controller.
  j.setMotorPosition( DEG2RAD( 40.0 ), 20.0, DEG2RAD( 300.0 ) );
  world.processTick( 0.01 );

  check( !rig.isSleeping(), "a motor command wakes the assembly" );

  long long t1 = world.totalCalcTime();
  for ( int s = 0; s < 300; ++s ) world.processTick( 0.01 );
  long long awake_us = world.totalCalcTime() - t1;

  printf( "     300 steps asleep: %lld us, 300 steps awake: %lld us  (%.1fx)\n",
    sleeping_us, awake_us, (double)awake_us / std::max( 1.0, (double)sleeping_us ) );

  check( sleeping_us * 5 < awake_us, "sleeping is at least 5x cheaper than solving" );

  // Explicit wake-up works too.
  {
    for ( int s = 0; s < 600 && !rig.isSleeping(); ++s )
      world.processTick( 0.01 );

    check( rig.isSleeping(), "falls asleep again after the motion stops" );
    rig.wakeUp();
    check( !rig.isSleeping(), "wakeUp() works" );
  }

  // With the feature off it must never sleep.
  {
    world.settings.sleep.enabled = false;
    for ( int s = 0; s < 400; ++s ) world.processTick( 0.01 );
    check( !rig.isSleeping(), "sleep.enabled = false never sleeps" );
  }
}

