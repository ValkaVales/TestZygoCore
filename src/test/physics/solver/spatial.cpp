#include "spatial.h"
#include <cmath>


namespace zygo {
namespace phys {

SpatialMatrix SpatialMatrix::rigidBodyInertia( Real mass, Vector3 const& com, Mat3 const& inertia_com )
{
  Mat3 const s = Mat3::skew( com );

  // A = Ic - m [c x][c x],  B = m [c x],  C = -m [c x] = B^T,  D = m * E
  SpatialMatrix r;
  r.A = inertia_com - ( s * s ) * mass;
  r.B = s * mass;
  r.C = r.B.transposed();
  r.D = Mat3::diagonal( mass, mass, mass );

  return r;
}

SpatialMatrix SpatialMatrix::outerProductScaled( SpatialVector const& u, Real inv_d )
{
  auto outer = []( Vector3 const& a, Vector3 const& b, Real k ) -> Mat3
  {
    return Mat3(
        a.x * b.x * k, a.x * b.y * k, a.x * b.z * k
      , a.y * b.x * k, a.y * b.y * k, a.y * b.z * k
      , a.z * b.x * k, a.z * b.y * k, a.z * b.z * k
      );
  };

  SpatialMatrix r;
  r.A = outer( u.top,    u.top,    inv_d );
  r.B = outer( u.top,    u.bottom, inv_d );
  r.C = outer( u.bottom, u.top,    inv_d );
  r.D = outer( u.bottom, u.bottom, inv_d );

  return r;
}

SpatialTransform SpatialTransform::rotationAboutAxis( Vector3 const& unit_axis, Real angle )
{
  // Rodrigues, giving the PARENT -> CHILD matrix: rotating the frame by +angle about the axis
  // means coordinates transform by the inverse of the body rotation, hence the sign of the
  // skew term below.
  Real const c = std::cos( angle );
  Real const s = std::sin( angle );

  Mat3 const k = Mat3::skew( unit_axis );
  Mat3 const e = Mat3::identity() - k * s + ( k * k ) * ( REAL_ONE - c );

  return SpatialTransform( e, Vector3( 0, 0, 0 ) );
}

SpatialMatrix SpatialTransform::transformInertiaToParent( SpatialMatrix const& i ) const
{
  // X = [ E, 0 ; F, E ] with F = -E [r x];   result = X^T I X
  Mat3 const& e = rotation;
  Mat3 const f = -( e * Mat3::skew( translation ) );

  // I * X
  Mat3 const m00 = i.A * e + i.B * f;
  Mat3 const m01 = i.B * e;
  Mat3 const m10 = i.C * e + i.D * f;
  Mat3 const m11 = i.D * e;

  // X^T * (I X)
  SpatialMatrix r;
  r.A = e.transposedMul( m00 ) + f.transposedMul( m10 );
  r.B = e.transposedMul( m01 ) + f.transposedMul( m11 );
  r.C = e.transposedMul( m10 );
  r.D = e.transposedMul( m11 );

  return r;
}

SpatialTransform SpatialTransform::operator* ( SpatialTransform const& b ) const
{
  // this: parent -> mid,  b: mid -> child.  Result: parent -> child.
  //   E = Eb * Ea
  //   r = ra + Ea^T * rb
  SpatialTransform r;
  r.rotation    = b.rotation * rotation;
  r.translation = translation + rotation.transposedMul( b.translation );

  return r;
}


// ------------------------------------------------------------------------------------ 6x6 solve
bool solveSpatial6x6( SpatialMatrix const& m, SpatialVector const& rhs, SpatialVector& out_x )
{
  Real a[6][6];

  for ( int i = 0; i < 3; ++i )
  {
    for ( int j = 0; j < 3; ++j )
    {
      a[i    ][j    ] = m.A( i, j );
      a[i    ][j + 3] = m.B( i, j );
      a[i + 3][j    ] = m.C( i, j );
      a[i + 3][j + 3] = m.D( i, j );
    }
  }

  Real b[6] =
  {
      rhs.top.x, rhs.top.y, rhs.top.z
    , rhs.bottom.x, rhs.bottom.y, rhs.bottom.z
  };

  // Gaussian elimination with partial pivoting. Six unknowns once per step is not worth a
  // cleverer factorization, and pivoting keeps it honest for inertias with very different
  // rotational and translational scales.
  for ( int col = 0; col < 6; ++col )
  {
    int pivot = col;
    Real best = std::fabs( a[col][col] );

    for ( int r = col + 1; r < 6; ++r )
    {
      Real const v = std::fabs( a[r][col] );

      if ( v > best )
      {
        best = v;
        pivot = r;
      }
    }

    if ( best < (Real)1e-12 )
      return false;

    if ( pivot != col )
    {
      for ( int j = 0; j < 6; ++j )
      {
        Real const t = a[col][j];
        a[col][j] = a[pivot][j];
        a[pivot][j] = t;
      }

      Real const t = b[col];
      b[col] = b[pivot];
      b[pivot] = t;
    }

    Real const inv = REAL_ONE / a[col][col];

    for ( int r = col + 1; r < 6; ++r )
    {
      Real const factor = a[r][col] * inv;

      if ( factor == REAL_ZERO )
        continue;

      for ( int j = col; j < 6; ++j )
        a[r][j] -= factor * a[col][j];

      b[r] -= factor * b[col];
    }
  }

  Real x[6];

  for ( int i = 5; i >= 0; --i )
  {
    Real sum = b[i];

    for ( int j = i + 1; j < 6; ++j )
      sum -= a[i][j] * x[j];

    x[i] = sum / a[i][i];
  }

  out_x.top    = Vector3( x[0], x[1], x[2] );
  out_x.bottom = Vector3( x[3], x[4], x[5] );

  return true;
}

} // namespace phys
} // namespace zygo
