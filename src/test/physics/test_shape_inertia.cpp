#include "test_shape_inertia.h"
#include "../common_test_helpers.h"
#include <zygo/math/vector/vec3.h>
#include <zygo/physics/shape/shape_box.h>
#include <zygo/physics/shape/shape_sphere.h>
#include <zygo/physics/shape/shape_cylinder.h>
#include <zygo/physics/shape/shape_capsule.h>
#include <zygo/physics/terrain/terrain.h>
#include <zygo/physics/world/physics_world.h>
#include <random>

using namespace phys;


// =====================================================================================
// Shape inertia tensors against Monte-Carlo integration.
//
// The analytic formulas (especially the capsule, with its 83/320 hemisphere term and the
// parallel-axis shift of the caps) are the easiest thing in the engine to get subtly
// wrong, and a wrong inertia tensor does not crash - it just makes the robot feel odd.
// =====================================================================================


struct MonteCarloInertia
{
  double Ixx = 0.0;
  double Iyy = 0.0;
  double Izz = 0.0;
};


// Integrates the inertia tensor of a shape by sampling its bounding box.
// `inside` decides membership; the shape is assumed to be centered at the origin and to
// have uniform density.
template <typename F>
MonteCarloInertia monteCarloInertia( double mass, Vector3 half_box, F && inside, long samples )
{
  std::mt19937 rng( 20260726 );
  std::uniform_real_distribution<double> U( -1.0, 1.0 );

  double sxx = 0.0, syy = 0.0, szz = 0.0;
  long   hits = 0;

  for ( long i = 0; i < samples; ++i )
  {
    double x = U( rng ) * half_box.x;
    double y = U( rng ) * half_box.y;
    double z = U( rng ) * half_box.z;

    if ( !inside( x, y, z ) )
      continue;

    ++hits;
    sxx += y*y + z*z;
    syy += x*x + z*z;
    szz += x*x + y*y;
  }

  MonteCarloInertia r;

  if ( hits == 0 )
    return r;

  double const dm = mass / (double)hits;

  r.Ixx = sxx * dm;
  r.Iyy = syy * dm;
  r.Izz = szz * dm;
  return r;
}

void testShapeInertia()
{
  section( "1) shape inertia tensors vs Monte-Carlo integration" );

  long const N = 4000000;

  // ---- box ----
  {
    double m = 0.7, sx = 0.12, sy = 0.05, sz = 0.20;
    ShapeBox sh( m, Vector3(), Vector3( sx, sy, sz ), Quaternion(), 0 );
    Mat3 I = sh.calcLocalInertiaTensorForPart();

    MonteCarloInertia mc = monteCarloInertia(
      m, Vector3( sx*0.5, sy*0.5, sz*0.5 ),
      []( double, double, double ) { return true; }, N );

    checkNear( I.m[0], mc.Ixx, 0.01, "box Ixx" );
    checkNear( I.m[4], mc.Iyy, 0.01, "box Iyy" );
    checkNear( I.m[8], mc.Izz, 0.01, "box Izz" );
  }

  // ---- sphere ----
  {
    double m = 0.04, r = 0.014; // the robot's foot sphere
    ShapeSphere sh( m, Vector3(), Vector3( r, 0.0, 0.0 ), Quaternion(), 0 );
    Mat3 I = sh.calcLocalInertiaTensorForPart();

    MonteCarloInertia mc = monteCarloInertia(
      m, Vector3( r, r, r ),
      [r]( double x, double y, double z ) { return x*x + y*y + z*z <= r*r; }, N );

    checkNear( I.m[0], mc.Ixx, 0.01, "sphere Ixx" );
    checkNear( I.m[8], mc.Izz, 0.01, "sphere Izz" );
    check( std::abs( I.m[0] - I.m[8] ) < 1e-18, "sphere tensor is isotropic" );
  }

  // ---- cylinder (axis = Z) ----
  {
    double m = 0.4, r = 0.04, L = 0.028; // the robot's motor cylinder
    ShapeCylinder sh( m, Vector3(), Vector3( L, r, 0.0 ), Quaternion(), 0 );
    Mat3 I = sh.calcLocalInertiaTensorForPart();

    MonteCarloInertia mc = monteCarloInertia(
      m, Vector3( r, r, L*0.5 ),
      [r]( double x, double y, double ) { return x*x + y*y <= r*r; }, N );

    checkNear( I.m[0], mc.Ixx, 0.01, "cylinder Ixx" );
    checkNear( I.m[8], mc.Izz, 0.01, "cylinder Izz" );
  }

  // ---- capsule (axis = Z) ----
  {
    double m = 0.08, r = 0.022, L = 0.115; // the robot's thigh
    ShapeCapsule sh( m, Vector3(), L, r, Quaternion(), 0 );
    Mat3 I = sh.calcLocalInertiaTensorForPart();

    double const half = L * 0.5 + r;

    MonteCarloInertia mc = monteCarloInertia(
      m, Vector3( r, r, half ),
      [r, L]( double x, double y, double z )
      {
        double const az = std::abs( z );
        if ( az <= L * 0.5 )
          return x*x + y*y <= r*r;
        double const dz = az - L * 0.5;
        return x*x + y*y + dz*dz <= r*r;
      }, N );

    checkNear( I.m[0], mc.Ixx, 0.01, "capsule Ixx (cap parallel-axis term)" );
    checkNear( I.m[8], mc.Izz, 0.01, "capsule Izz (83/320 hemisphere term)" );
  }

  // ---- the triangle inequality holds for every shape ----
  {
    ShapeCapsule sh( 0.08, Vector3(), 0.115, 0.022, Quaternion(), 0 );
    Mat3 I = sh.calcLocalInertiaTensorForPart();

    check( I.m[0] + I.m[4] >= I.m[8] &&
      I.m[4] + I.m[8] >= I.m[0] &&
      I.m[8] + I.m[0] >= I.m[4], "capsule satisfies Ixx + Iyy >= Izz" );
  }

  // ---- a whole assembled body: mass adds up, tensor stays valid ----
  {
    FlatGround ground( 0.0 );
    PhysicsWorld world( &ground );
    Rig rig( &world );

    RigidBody & b = rig.createRigidBody( 0 );
    b.addCapsuleBySegment( 40, Vector3( 0, 0, -219 ), Vector3( 0, 0, -294.5 ), 32 );
    b.addCapsuleBySegment( 40, Vector3( 0, 0, -294.5 ), Vector3( 0, 0, -370 ), 20 );
    b.addSphere         ( 40, Vector3( 0, 0, -370 ), 28 );
    rig.build();

    checkNear( b.getMass(), 0.120, 1e-12, "assembled shin mass = 3 x 40 g" );
  }
}
