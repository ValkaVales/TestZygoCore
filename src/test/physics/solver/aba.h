#pragma once

// Featherstone's Articulated Body Algorithm: exact forward dynamics for a tree of rigid bodies
// joined by revolute joints, in O(n), with no iteration and no convergence to wait for.
//
// WHY THIS EXISTS
//
// The engine's normal solver treats every joint as a constraint and removes the violation by
// repeated impulses. Information travels along a chain roughly one joint per iteration, so a leg of
// three joints carrying a load needs a good few dozen sweeps before the shoulder "knows" what the
// foot is doing. Stop early and the leftover is a residual acceleration - visible as tremble.
//
// The ABA instead computes, for each body, the 6x6 "articulated inertia": the inertia that body
// APPEARS to have once everything hanging off it is accounted for. With that, one sweep out from
// the root gives the exact joint accelerations. No iteration count to trade against quality.
//
// WHAT IT DOES NOT DO
//
// Contacts. The ABA answers "given these joint torques, what are the accelerations", and a foot
// on the ground is not a torque - it is an inequality constraint. Section "Contacts" in the
// README describes the two ways to add them. This module is the exact-joints half, which is the
// half responsible for the tremble.
//
// MODEL LAYOUT
//
// Body 0 is the root. It is either fixed (a test rig bolted to the bench) or floating (a robot in
// mid-air, 6 extra degrees of freedom). Bodies 1..n-1 each have exactly one parent, which must
// appear EARLIER in the array - so a single forward loop is already a valid outward pass.
//
// Each body carries its own frame, whose origin sits on its joint axis. The joint transform
// joint_to_parent is the fixed part (where the joint sits on the parent); the rotation by q about
// the axis is the moving part.

#include "spatial.h"
#include <vector>


namespace zygo {
namespace phys {

struct AbaBody
{
  int parent;                       // -1 for the root

  SpatialTransform joint_to_parent; // fixed: parent frame -> this body's frame at q = 0
  Vector3 joint_axis;               // unit, in this body's frame

  Real    mass;
  Vector3 com;                      // centre of mass in this body's frame
  Mat3    inertia_com;              // rotational inertia about the centre of mass, body axes

  AbaBody()
    : parent      ( -1 )
    , joint_axis  ( 0, 0, 1 )
    , mass        ( REAL_ZERO )
    , com         ( 0, 0, 0 )
    , inertia_com ( Mat3::zero() )
  {}
};


class AbaModel
{
private:
  std::vector<AbaBody> bodies;
  bool floating_base;

public:
  explicit AbaModel( bool floating_base = true ) : floating_base( floating_base ) {}

  // Returns the index of the new body. parent must be an index already added, or -1 for the root.
  int addBody( int parent, SpatialTransform const& joint_to_parent, Vector3 const& joint_axis,
               Real mass, Vector3 const& com, Mat3 const& inertia_com );

  int bodiesCount() const { return (int)bodies.size(); }
  int jointsCount() const { return bodiesCount() > 0 ? bodiesCount() - 1 : 0; }

  AbaBody const& body( int i ) const { return bodies[(size_t)i]; }
  AbaBody      & body( int i )       { return bodies[(size_t)i]; }

  bool isFloatingBase() const { return floating_base; }
  void setFloatingBase( bool on ) { floating_base = on; }

  bool isValid() const; // parents come before children, masses positive
};


// Everything that changes from step to step.
struct AbaState
{
  std::vector<Real> q;   // joint angles,   size jointsCount()
  std::vector<Real> qd;  // joint speeds

  SpatialVector base_velocity; // in the ROOT body's frame; ignored for a fixed base

  void resize( AbaModel const& model );
};


// Scratch and results. Kept in one object so a solver can be reused without reallocating.
class AbaSolver
{
private:
  std::vector<SpatialTransform> x_parent;   // parent -> body, including the joint rotation
  std::vector<SpatialVector>    v;          // spatial velocity, body frame
  std::vector<SpatialVector>    c;          // velocity-product term
  std::vector<SpatialVector>    a;          // spatial acceleration, body frame
  std::vector<SpatialMatrix>    ia;         // articulated inertia
  std::vector<SpatialVector>    pa;         // articulated bias force
  std::vector<SpatialVector>    u;
  std::vector<Real>             d;
  std::vector<Real>             uu;
  std::vector<SpatialVector>    f_ext;      // external force per body, in the body's own frame

  std::vector<Real>             qdd;
  SpatialVector                 base_acceleration;

public:
  void prepare( AbaModel const& model );

  // Clears the external forces. Call before adding gravity or contact forces for this step.
  void clearExternalForces();

  // Adds a force expressed in the BODY's own frame, as a spatial force about that frame's origin.
  void addExternalForce( int body, SpatialVector const& force_in_body_frame );

  // Convenience: uniform gravity, given in world coordinates.
  void addGravity( AbaModel const& model, AbaState const& state, Vector3 const& gravity_world );

  // Forward dynamics. tau has one entry per joint; pass nullptr for zero torques.
  // Fills jointAcceleration() and baseAcceleration().
  bool forwardDynamics( AbaModel const& model, AbaState const& state, Real const* tau );

  // Inverse dynamics (recursive Newton-Euler): given desired accelerations, what torques are
  // needed. Used here mostly to CHECK forwardDynamics - feeding its own answer back must return
  // the torques it started from.
  void inverseDynamics( AbaModel const& model, AbaState const& state,
                        Real const* qdd_in, SpatialVector const& base_accel_in,
                        Real* out_tau, SpatialVector* out_base_force );

  Real const* jointAcceleration() const { return qdd.data(); }
  SpatialVector const& baseAcceleration() const { return base_acceleration; }

  // World-frame rotation of each body, filled by the last forwardDynamics/kinematics call.
  // Useful for drawing and for placing contact points.
  void computeKinematics( AbaModel const& model, AbaState const& state );

  SpatialTransform const& bodyTransformFromParent( int i ) const { return x_parent[(size_t)i]; }
  SpatialVector const& bodyVelocity( int i ) const { return v[(size_t)i]; }

  // Total kinetic energy, for conservation checks.
  Real kineticEnergy( AbaModel const& model, AbaState const& state );

private:
  void computeVelocities( AbaModel const& model, AbaState const& state );
};

} // namespace phys
} // namespace zygo
