#include "aba.h"
#include <zygo/core/assert.h>


namespace zygo {
namespace phys {

int AbaModel::addBody( int parent, SpatialTransform const& joint_to_parent, Vector3 const& joint_axis,
                       Real mass, Vector3 const& com, Mat3 const& inertia_com )
{
  ZgAssert( parent < (int)bodies.size() ); // parents must already exist - that is what makes one loop enough

  AbaBody b;
  b.parent          = parent;
  b.joint_to_parent = joint_to_parent;
  b.joint_axis      = joint_axis;
  b.mass            = mass;
  b.com             = com;
  b.inertia_com     = inertia_com;

  Real const len = b.joint_axis.length();

  if ( len > (Real)1e-9 )
    b.joint_axis = b.joint_axis / len;

  bodies.push_back( b );

  return (int)bodies.size() - 1;
}

bool AbaModel::isValid() const
{
  if ( bodies.empty() )
    return false;

  if ( bodies[0].parent != -1 )
    return false;

  for ( size_t i = 1; i < bodies.size(); ++i )
  {
    if ( bodies[i].parent < 0 || bodies[i].parent >= (int)i )
      return false;

    if ( bodies[i].mass <= REAL_ZERO )
      return false;
  }

  return true;
}

void AbaState::resize( AbaModel const& model )
{
  q .assign( (size_t)model.jointsCount(), REAL_ZERO );
  qd.assign( (size_t)model.jointsCount(), REAL_ZERO );

  base_velocity = SpatialVector::zero();
}


// ------------------------------------------------------------------------------------ setup
void AbaSolver::prepare( AbaModel const& model )
{
  const size_t n = (size_t)model.bodiesCount();

  x_parent.assign( n, SpatialTransform::identity() );
  v       .assign( n, SpatialVector::zero() );
  c       .assign( n, SpatialVector::zero() );
  a       .assign( n, SpatialVector::zero() );
  ia      .assign( n, SpatialMatrix::zero() );
  pa      .assign( n, SpatialVector::zero() );
  u       .assign( n, SpatialVector::zero() );
  d       .assign( n, REAL_ZERO );
  uu      .assign( n, REAL_ZERO );
  f_ext   .assign( n, SpatialVector::zero() );

  qdd.assign( (size_t)model.jointsCount(), REAL_ZERO );
}

void AbaSolver::clearExternalForces()
{
  for ( size_t i = 0; i < f_ext.size(); ++i )
    f_ext[i] = SpatialVector::zero();
}

void AbaSolver::addExternalForce( int body, SpatialVector const& force_in_body_frame )
{
  f_ext[(size_t)body] += force_in_body_frame;
}


// ------------------------------------------------------------------------------------ kinematics
void AbaSolver::computeVelocities( AbaModel const& model, AbaState const& state )
{
  const int n = model.bodiesCount();

  // Root.
  x_parent[0] = SpatialTransform::identity();
  v[0] = model.isFloatingBase() ? state.base_velocity : SpatialVector::zero();
  c[0] = SpatialVector::zero();

  for ( int i = 1; i < n; ++i )
  {
    AbaBody const& b = model.body( i );
    const int p = b.parent;
    const int j = i - 1; // joint index

    // parent -> body = (rotation about the joint axis by q) applied after the fixed offset
    x_parent[(size_t)i] = b.joint_to_parent * SpatialTransform::rotationAboutAxis( b.joint_axis, state.q[(size_t)j] );

    SpatialVector const v_joint( b.joint_axis * state.qd[(size_t)j], Vector3( 0, 0, 0 ) );

    v[(size_t)i] = x_parent[(size_t)i].applyMotion( v[(size_t)p] ) + v_joint;

    // The velocity-product term: what the body accelerates by even at zero joint acceleration.
    c[(size_t)i] = crossMotion( v[(size_t)i], v_joint );
  }
}

void AbaSolver::computeKinematics( AbaModel const& model, AbaState const& state )
{
  computeVelocities( model, state );
}

void AbaSolver::addGravity( AbaModel const& model, AbaState const& state, Vector3 const& gravity_world )
{
  // Gravity enters as an external force on every body. In spatial terms that is exactly
  // I * (0 ; g) with g expressed in the body's own frame, which is what makes it a one-liner.
  //
  // The world orientation of each body is needed to rotate g. Accumulate it while walking down
  // the tree: R_world_of_body = R_of_parent * E_i^T.
  const int n = model.bodiesCount();

  std::vector<Mat3> rot_world( (size_t)n, Mat3::identity() );

  computeVelocities( model, state );

  for ( int i = 0; i < n; ++i )
  {
    if ( i > 0 )
    {
      const int p = model.body( i ).parent;
      rot_world[(size_t)i] = rot_world[(size_t)p] * x_parent[(size_t)i].rotation.transposed();
    }

    AbaBody const& b = model.body( i );

    Vector3 const g_body = rot_world[(size_t)i].transposedMul( gravity_world );

    SpatialMatrix const inertia = SpatialMatrix::rigidBodyInertia( b.mass, b.com, b.inertia_com );

    f_ext[(size_t)i] += inertia * SpatialVector( Vector3( 0, 0, 0 ), g_body );
  }
}


// ------------------------------------------------------------------------------------ forward dynamics
// Featherstone, Table 7.1, with the floating base handled as in section 9.3: the root's own
// articulated inertia and bias force give its acceleration directly from a 6x6 solve.
bool AbaSolver::forwardDynamics( AbaModel const& model, AbaState const& state, Real const* tau )
{
  const int n = model.bodiesCount();

  computeVelocities( model, state );

  // --- pass 1, root to tips: articulated inertia starts as the body's own ---
  for ( int i = 0; i < n; ++i )
  {
    AbaBody const& b = model.body( i );

    SpatialMatrix const inertia = SpatialMatrix::rigidBodyInertia( b.mass, b.com, b.inertia_com );

    ia[(size_t)i] = inertia;

    // The bias force: what this body needs even at zero acceleration, minus whatever is pushing it.
    pa[(size_t)i] = crossForce( v[(size_t)i], inertia * v[(size_t)i] ) - f_ext[(size_t)i];
  }

  // --- pass 2, tips to root: fold each child into its parent ---
  for ( int i = n - 1; i >= 1; --i )
  {
    AbaBody const& b = model.body( i );
    const int p = b.parent;
    const int j = i - 1;

    SpatialVector const s( b.joint_axis, Vector3( 0, 0, 0 ) );

    u[(size_t)i]  = ia[(size_t)i] * s;
    d[(size_t)i]  = s.dot( u[(size_t)i] );

    if ( d[(size_t)i] < (Real)1e-12 )
      return false; // a joint with no inertia about its own axis - the model is broken

    uu[(size_t)i] = ( tau ? tau[(size_t)j] : REAL_ZERO ) - s.dot( pa[(size_t)i] );

    Real const inv_d = REAL_ONE / d[(size_t)i];

    // The child, as seen through its joint, adds this much to the parent.
    SpatialMatrix const ia_folded = ia[(size_t)i] - SpatialMatrix::outerProductScaled( u[(size_t)i], inv_d );
    SpatialVector const pa_folded = pa[(size_t)i] + ia_folded * c[(size_t)i] + u[(size_t)i] * ( uu[(size_t)i] * inv_d );

    ia[(size_t)p] += x_parent[(size_t)i].transformInertiaToParent( ia_folded );
    pa[(size_t)p] += x_parent[(size_t)i].applyForceInverse( pa_folded );
  }

  // --- root acceleration ---
  if ( model.isFloatingBase() )
  {
    if ( !solveSpatial6x6( ia[0], -pa[0], a[0] ) )
      return false;
  }
  else
  {
    a[0] = SpatialVector::zero();
  }

  base_acceleration = a[0];

  // --- pass 3, root to tips: joint accelerations ---
  for ( int i = 1; i < n; ++i )
  {
    AbaBody const& b = model.body( i );
    const int p = b.parent;
    const int j = i - 1;

    SpatialVector const s( b.joint_axis, Vector3( 0, 0, 0 ) );

    SpatialVector const a_prime = x_parent[(size_t)i].applyMotion( a[(size_t)p] ) + c[(size_t)i];

    qdd[(size_t)j] = ( uu[(size_t)i] - u[(size_t)i].dot( a_prime ) ) / d[(size_t)i];

    a[(size_t)i] = a_prime + s * qdd[(size_t)j];
  }

  return true;
}


// ------------------------------------------------------------------------------------ inverse dynamics
// Recursive Newton-Euler, Featherstone Table 5.1. Out it goes with accelerations, back it comes
// with the torques that would produce them.
void AbaSolver::inverseDynamics( AbaModel const& model, AbaState const& state,
                                 Real const* qdd_in, SpatialVector const& base_accel_in,
                                 Real* out_tau, SpatialVector* out_base_force )
{
  const int n = model.bodiesCount();

  computeVelocities( model, state );

  std::vector<SpatialVector> f( (size_t)n );

  a[0] = model.isFloatingBase() ? base_accel_in : SpatialVector::zero();

  for ( int i = 0; i < n; ++i )
  {
    AbaBody const& b = model.body( i );

    if ( i > 0 )
    {
      const int j = i - 1;
      SpatialVector const s( b.joint_axis, Vector3( 0, 0, 0 ) );

      a[(size_t)i] = x_parent[(size_t)i].applyMotion( a[(size_t)b.parent] )
                   + s * ( qdd_in ? qdd_in[(size_t)j] : REAL_ZERO )
                   + c[(size_t)i];
    }

    SpatialMatrix const inertia = SpatialMatrix::rigidBodyInertia( b.mass, b.com, b.inertia_com );

    f[(size_t)i] = inertia * a[(size_t)i]
                 + crossForce( v[(size_t)i], inertia * v[(size_t)i] )
                 - f_ext[(size_t)i];
  }

  for ( int i = n - 1; i >= 1; --i )
  {
    AbaBody const& b = model.body( i );
    const int j = i - 1;

    SpatialVector const s( b.joint_axis, Vector3( 0, 0, 0 ) );

    if ( out_tau )
      out_tau[(size_t)j] = s.dot( f[(size_t)i] );

    f[(size_t)b.parent] += x_parent[(size_t)i].applyForceInverse( f[(size_t)i] );
  }

  if ( out_base_force )
    *out_base_force = f[0];
}


Real AbaSolver::kineticEnergy( AbaModel const& model, AbaState const& state )
{
  computeVelocities( model, state );

  Real energy = REAL_ZERO;

  for ( int i = 0; i < model.bodiesCount(); ++i )
  {
    AbaBody const& b = model.body( i );

    SpatialMatrix const inertia = SpatialMatrix::rigidBodyInertia( b.mass, b.com, b.inertia_com );

    energy += REAL_HALF * v[(size_t)i].dot( inertia * v[(size_t)i] );
  }

  return energy;
}

} // namespace phys
} // namespace zygo
