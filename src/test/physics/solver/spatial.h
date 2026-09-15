#pragma once

// Spatial (6D) algebra - the vocabulary Featherstone's algorithms are written in.
//
// A spatial MOTION vector packs an angular and a linear part:  m = ( omega ; v ),
// where v is the velocity of the body-fixed point that currently coincides with the frame ORIGIN -
// not the velocity of the centre of mass. A spatial FORCE vector packs  f = ( n ; f ), where n is
// the moment about that same origin.
//
// The pay-off is that a whole rigid body's dynamics becomes one 6x6 linear relation, f = I a, and
// a chain of bodies composes by ordinary matrix algebra. That is what makes an O(n) exact solve
// possible at all.
//
// Conventions follow Featherstone, "Rigid Body Dynamics Algorithms" (2008), which is also where
// the algorithm tables referenced in aba.cpp come from.

#include <zygo/core/types.h>
#include <zygo/math/vector/vec3.h>
#include <zygo/math/matrix/small_fast_matrix/mat3.h>


namespace zygo {
namespace phys {

// ------------------------------------------------------------------------------------ SpatialVector
struct SpatialVector
{
  Vector3 top;    // motion: angular velocity / acceleration.   force: moment about the origin
  Vector3 bottom; // motion: linear velocity of the origin      force: linear force

  SpatialVector() : top( 0, 0, 0 ), bottom( 0, 0, 0 ) {}
  SpatialVector( Vector3 const& top, Vector3 const& bottom ) : top( top ), bottom( bottom ) {}

  static SpatialVector zero() { return SpatialVector(); }

  SpatialVector operator+ ( SpatialVector const& o ) const { return SpatialVector( top + o.top, bottom + o.bottom ); }
  SpatialVector operator- ( SpatialVector const& o ) const { return SpatialVector( top - o.top, bottom - o.bottom ); }
  SpatialVector operator* ( Real s ) const { return SpatialVector( top * s, bottom * s ); }
  SpatialVector operator- () const { return SpatialVector( -top, -bottom ); }

  SpatialVector& operator+= ( SpatialVector const& o ) { top += o.top; bottom += o.bottom; return *this; }
  SpatialVector& operator-= ( SpatialVector const& o ) { top -= o.top; bottom -= o.bottom; return *this; }

  // The scalar product that pairs a motion vector with a force vector, m . f = omega.n + v.f.
  Real dot( SpatialVector const& o ) const { return top * o.top + bottom * o.bottom; }
};


// m1 x m2 : the spatial cross product of two MOTION vectors.
inline SpatialVector crossMotion( SpatialVector const& v, SpatialVector const& m )
{
  return SpatialVector(
      v.top.crossProduct( m.top )
    , v.top.crossProduct( m.bottom ) + v.bottom.crossProduct( m.top )
    );
}

// v x* f : the DUAL cross product, motion against force. Note the different shape - it is the
// transpose-negative of the one above, not the same operation.
inline SpatialVector crossForce( SpatialVector const& v, SpatialVector const& f )
{
  return SpatialVector(
      v.top.crossProduct( f.top ) + v.bottom.crossProduct( f.bottom )
    , v.top.crossProduct( f.bottom )
    );
}


// ------------------------------------------------------------------------------------ SpatialMatrix
// A general symmetric 6x6, stored as four 3x3 blocks. Acting on a motion vector it produces a force:
//
//     n = A * omega + B * v
//     f = C * omega + D * v
//
// A rigid body's inertia is a special case of this; an ARTICULATED body inertia - the thing the
// algorithm actually propagates - is not, which is why the general form is needed.
struct SpatialMatrix
{
  Mat3 A, B, C, D;

  SpatialMatrix() : A( Mat3::zero() ), B( Mat3::zero() ), C( Mat3::zero() ), D( Mat3::zero() ) {}
  SpatialMatrix( Mat3 const& a, Mat3 const& b, Mat3 const& c, Mat3 const& d ) : A( a ), B( b ), C( c ), D( d ) {}

  static SpatialMatrix zero() { return SpatialMatrix(); }

  SpatialVector operator* ( SpatialVector const& v ) const
  {
    return SpatialVector( A * v.top + B * v.bottom, C * v.top + D * v.bottom );
  }

  SpatialMatrix operator+ ( SpatialMatrix const& o ) const { return SpatialMatrix( A + o.A, B + o.B, C + o.C, D + o.D ); }
  SpatialMatrix operator- ( SpatialMatrix const& o ) const { return SpatialMatrix( A - o.A, B - o.B, C - o.C, D - o.D ); }

  SpatialMatrix& operator+= ( SpatialMatrix const& o ) { A += o.A; B += o.B; C += o.C; D += o.D; return *this; }

  // Rigid-body inertia in a frame where the centre of mass sits at com and the rotational inertia
  // ABOUT THE CENTRE OF MASS is inertia_com.
  //
  //     f = m ( v + omega x c )              linear momentum
  //     n = Ic omega + c x f                 angular momentum about the frame origin
  static SpatialMatrix rigidBodyInertia( Real mass, Vector3 const& com, Mat3 const& inertia_com );

  // Outer product u * u^T / d, the rank-1 term the articulated inertia is reduced by at each joint.
  static SpatialMatrix outerProductScaled( SpatialVector const& u, Real inv_d );
};


// ------------------------------------------------------------------------------------ SpatialTransform
// A Plucker transform: the child frame's origin sits at translation (in parent coordinates) and its
// axes are the parent's rotated by rotation (a parent -> child rotation matrix).
//
//     X      = [  E        0  ]      (acts on motion vectors)
//              [ -E r x    E  ]
//
// The force transform is the inverse transpose of that, which is why applyForce() below is not
// simply applyMotion() with the same blocks - a recurring source of sign errors.
struct SpatialTransform
{
  Mat3    rotation;    // parent -> child
  Vector3 translation; // child origin, in parent coordinates

  SpatialTransform() : rotation( Mat3::identity() ), translation( 0, 0, 0 ) {}
  SpatialTransform( Mat3 const& rot, Vector3 const& tr ) : rotation( rot ), translation( tr ) {}

  static SpatialTransform identity() { return SpatialTransform(); }

  // Rotation by angle about a unit axis, no translation.
  static SpatialTransform rotationAboutAxis( Vector3 const& unit_axis, Real angle );

  // parent -> child
  SpatialVector applyMotion( SpatialVector const& m ) const
  {
    Vector3 const w = rotation * m.top;
    return SpatialVector( w, rotation * ( m.bottom - translation.crossProduct( m.top ) ) );
  }

  // child -> parent
  SpatialVector applyMotionInverse( SpatialVector const& m ) const
  {
    Vector3 const w = rotation.transposedMul( m.top );
    return SpatialVector( w, rotation.transposedMul( m.bottom ) + translation.crossProduct( w ) );
  }

  // parent -> child, for force vectors
  SpatialVector applyForce( SpatialVector const& f ) const
  {
    return SpatialVector( rotation * ( f.top - translation.crossProduct( f.bottom ) ), rotation * f.bottom );
  }

  // child -> parent, for force vectors. This is the "X^T" of the algorithm tables.
  SpatialVector applyForceInverse( SpatialVector const& f ) const
  {
    Vector3 const lin = rotation.transposedMul( f.bottom );
    return SpatialVector( rotation.transposedMul( f.top ) + translation.crossProduct( lin ), lin );
  }

  // Congruence transform of an inertia from the child frame into the parent frame: X^T I X.
  SpatialMatrix transformInertiaToParent( SpatialMatrix const& inertia_in_child ) const;

  // this then other, i.e. parent -> this -> other.
  SpatialTransform operator* ( SpatialTransform const& child_of_this ) const;
};


// Solves a symmetric positive definite 6x6 system, m * x = rhs, by LDL^T.
// Returns false if the matrix turns out not to be positive definite - which for an articulated
// inertia means the model itself is broken (zero mass, singular inertia tensor).
bool solveSpatial6x6( SpatialMatrix const& m, SpatialVector const& rhs, SpatialVector& out_x );

} // namespace phys
} // namespace zygo
