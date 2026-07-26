#include "test_momentum.h"
#include "../common_test_helpers.h"
#include <zygo/physics/terrain/terrain.h>
#include <zygo/physics/world/physics_world.h>

using namespace phys;


// =====================================================================================
// Momentum and angular momentum conservation across a hinge.
//
// Every constraint impulse is applied as +J on one body and -J on the other at the SAME
// world point, so LINEAR momentum is conserved to the last bit - including the Baumgarte
// bias impulses, which add energy but never momentum.
//
// Angular momentum is conserved only up to the integrator: the impulses themselves are
// exact, but the bodies rotate between substeps. The error is O(h^2) and this test pins
// that down rather than pretending it is zero.
//
// Note the kick is applied to ONE body, which instantly violates the joint. A rigid joint
// has to absorb that discontinuity inelastically, so the first step legitimately destroys
// a large part of the kick energy. Everything is measured AFTER that first step.
// =====================================================================================


// Builds an isolated 3-link chain, kicks it, and reports the drifts.
struct ConsResult
{
  double dp_rel;
  double dL_rel;
  double dE_rel;

  double p;
  double L;
};


ConsResult runConservation( int position_iterations, int substeps, double kick )
{
  FlatGround ground( -1000.0 );      // far away, never touched
  PhysicsWorld world( &ground );
  world.settings.gravity.enabled = false;  // isolated system: no external forces
  world.settings.step.position_iterations = position_iterations;
  world.settings.step.substeps = substeps;

  Rig rig( &world );

  RigidBody & l1 = rig.createRigidBody( 0 );
  RigidBody & l2 = rig.createRigidBody( 0 );
  RigidBody & l3 = rig.createRigidBody( 0 );

  l1.addCapsuleBySegment( 300, Vector3( 0, 0,    0 ), Vector3( 0, 0, -150 ), 30 );
  l2.addCapsuleBySegment( 200, Vector3( 0, 0, -150 ), Vector3( 0, 0, -300 ), 25 );
  l3.addCapsuleBySegment( 120, Vector3( 0, 0, -300 ), Vector3( 0, 0, -450 ), 20 );
  rig.build();

  rig.createJoint( &l1, &l2, Vector3( 0, 0, -150 ), Vector3( 0, 1, 0 ) );
  rig.createJoint( &l2, &l3, Vector3( 0, 0, -300 ), Vector3( 0, 1, 0 ) );
  rig.done();
  world.addObject( rig );

  // An off-center kick gives it both momentum and spin.
  l3.applyImpulseAtWorldPoint( Vector3( kick, kick * 0.35, 0.0 ),
    l3.centerOfMassPos() + Vector3( 0.02, 0, 0.03 ) );

  // The kick lands on ONE body, which instantly violates the joints. A rigid joint has
  // to absorb that discontinuity inelastically, so the first step legitimately destroys
  // part of the kick energy. Everything below is measured after it.
  world.processTick( 0.01 );

  Vector3 p0, L0; double e0 = 0.0;
  rig.calcMainPhysicalParameters( rig.curTotalCenterOfMass(), p0, L0, e0 );

  ConsResult r{ 0.0, 0.0, 0.0, p0.length(), L0.length() };
  double e_last = e0;

  for ( int s = 0; s < 499; ++s )
  {
    world.processTick( 0.01 );

    Vector3 p, L; double e = 0.0;
    rig.calcMainPhysicalParameters( rig.curTotalCenterOfMass(), p, L, e );

    r.dp_rel = std::max( r.dp_rel, (double)( ( p - p0 ).length() / p0.length() ) );
    r.dL_rel = std::max( r.dL_rel, (double)( ( L - L0 ).length() / L0.length() ) );
    e_last = e;
  }

  r.dE_rel = ( e_last - e0 ) / e0;
  return r;
}

void testConservation()
{
  section( "2) momentum and angular momentum conservation (isolated 3-link chain)" );

  // ---- A. what the IMPULSE solver alone guarantees ----
  ConsResult v = runConservation( 0, 5, 0.20 );

  printf( "     velocity solver only (position_iterations = 0):\n" );
  printf( "       |p| = %.4f kg*m/s   drift %.2e relative\n", v.p, v.dp_rel );
  printf( "       |L| = %.4f kg*m^2/s drift %.2e relative\n", v.L, v.dL_rel );
  printf( "       kinetic energy %+.2f%% over 5 s\n", v.dE_rel * 100.0 );

  check( v.p > 1e-3 && v.L > 1e-4, "the test actually put momentum and spin into the system" );

  // Every impulse is +J on one body and -J on the other at the same world point:
  // linear momentum cannot change at all, down to the last bit.
  check( v.dp_rel < 1e-11, "linear momentum is conserved exactly" );

  // Angular momentum is only conserved up to the integrator: the impulses are exact,
  // but the bodies rotate between substeps.
  check( v.dL_rel < 1e-3, "angular momentum is conserved to integrator accuracy" );

  // Sequential impulses are mildly dissipative; warm starting and Baumgarte could in
  // principle pump energy in instead. Neither may happen at any noticeable rate.
  check( v.dE_rel > -0.02 && v.dE_rel < 0.005, "kinetic energy neither bleeds away nor blows up" );

  // ---- B. the angular error must be a DISCRETIZATION error, i.e. it must converge ----
  {
    double prev = 1e30;
    bool converging = true;

    for ( int substeps : { 5, 20, 50 } )
    {
      ConsResult r = runConservation( 0, substeps, 0.20 );
      printf( "       substeps %2d -> dL/|L| = %.2e\n", substeps, r.dL_rel );

      if ( r.dL_rel > prev * 0.6 ) converging = false;
      prev = r.dL_rel;
    }

    check( converging, "the angular momentum error shrinks with the substep" );
  }

  // ---- C. the price of the position solver ----
  //
  // The position phase is a GEOMETRIC correction: it moves bodies without touching
  // their velocities, so it necessarily changes angular momentum (L has an r x mv term)
  // and drains energy. That is not a defect - it is what buys drift-free joints - but it
  // does mean the assembly is not a conservative system once it is on, and it is worth
  // knowing how much it costs.
  ConsResult pos = runConservation( 10, 5, 0.20 );

  printf( "     with the position solver on (position_iterations = 10):\n" );
  printf( "       dL/|L| = %.2e (vs %.2e without)   energy %+.2f%% (vs %+.2f%%)\n",
    pos.dL_rel, v.dL_rel, pos.dE_rel * 100.0, v.dE_rel * 100.0 );

  check( pos.dp_rel < 1e-11, "the position solver does not touch linear momentum" );
  check( pos.dL_rel < 0.05,  "the position solver costs less than 5% of angular momentum" );
}

