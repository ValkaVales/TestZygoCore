#include "test_mat3.h"
#include <zygo/math/matrix/small_fast_matrix/mat3.h>
#include <zygo/math/matrix/matrix.h>
#include <zygo/random/random.h>
#include <chrono>
#include <vector>
#include <stdio.h>

using Clock = std::chrono::high_resolution_clock;

using namespace zygo;


static void mat3ToMatrix( Mat3 const& s, Matrix& d )
{
  d.set9( s.m[0], s.m[1], s.m[2],
    s.m[3], s.m[4], s.m[5],
    s.m[6], s.m[7], s.m[8] );
}

static double nsPerOp( Clock::time_point t1, Clock::time_point t2, long long n )
{
  return std::chrono::duration_cast<std::chrono::nanoseconds>( t2 - t1 ).count() / (double)n;
}

// ѕул случайных матриц: одни и те же данные дл€ обеих реализаций.
// —тепень двойки, чтобы индекс считалс€ как i & (POOL-1).
static const int POOL = 1024;

struct CrossTestPool
{
  std::vector<Mat3>   pa, pb, pspd;
  std::vector<Matrix> qa, qb, qspd;

  CrossTestPool()
  {
    pa.resize( POOL );  pb.resize( POOL );  pspd.resize( POOL );
    qa.reserve( POOL );  qb.reserve( POOL );  qspd.reserve( POOL );

    for ( int i = 0; i < POOL; ++i )
    {
      Mat3 a, b;
      do { for ( int k = 0; k < 9; ++k ) a.m[k] = Random::rand( -3, 3 ); }
      while ( std::fabs( a.determinant() ) < (Real)0.3 ); // подальше от вырождени€
      do { for ( int k = 0; k < 9; ++k ) b.m[k] = Random::rand( -3, 3 ); }
      while ( std::fabs( b.determinant() ) < (Real)0.3 );
      pa[i] = a;
      pb[i] = b;

      // SPD: C*C^T + 1.5*E
      Mat3 c;
      for ( int k = 0; k < 9; ++k ) c.m[k] = Random::rand( -1, 1 );
      Mat3 spd = c.mulTransposedRight( c );
      spd.m[0] += (Real)1.5;
      spd.m[4] += (Real)1.5;
      spd.m[8] += (Real)1.5;
      pspd[i] = spd;

      qa  .emplace_back( 3, 3 );  mat3ToMatrix( a,   qa  [i] );
      qb  .emplace_back( 3, 3 );  mat3ToMatrix( b,   qb  [i] );
      qspd.emplace_back( 3, 3 );  mat3ToMatrix( spd, qspd[i] );
    }
  }
};


void testMat3VsMatrix_correctness()
{
  printf( "====================================== testMat3VsMatrix_correctness()\n" );

  CrossTestPool pool;

  Real worst_mul = REAL_ZERO;
  Real worst_inv = REAL_ZERO;

  for ( int i = 0; i < POOL; ++i )
  {
    // умножение: Mat3 против Matrix
    Mat3   c1 = pool.pa[i] * pool.pb[i];
    Matrix c2 = pool.qa[i] * pool.qb[i];

    for ( int k = 0; k < 9; ++k )
      updMax( worst_mul, std::fabs( c1.m[k] - c2.getArr()[k] ) );

    // инверси€: Mat3::tryInverse против Matrix::inverse3x3
    Mat3 i1;
    ZgAssertRelease( pool.pa[i].tryInverse( i1 ) );
    Matrix i2 = pool.qa[i].inverse3x3();

    for ( int k = 0; k < 9; ++k )
      updMax( worst_inv, std::fabs( i1.m[k] - i2.getArr()[k] ) );
  }

  printf( "  |Mat3_mul - Matrix_mul| = %.3e\n", worst_mul );
  printf( "  |Mat3_inv - Matrix_inv| = %.3e\n", worst_inv );

  // ‘ормулы идентичны, пор€док операций совпадает - расхождение должно быть
  // нулевым или на уровне последнего ульпа. ƒопуск с большим запасом:
  ZgAssertRelease( worst_mul <= (Real)1e-12 );
  ZgAssertRelease( worst_inv <= (Real)1e-12 );
}


void testMat3VsMatrix_speed()
{
  printf( "====================================== testMat3VsMatrix_speed()\n" );

  CrossTestPool pool;

  const long long N  = 100000000; // Mat3: наносекунды на операцию
  const long long NM = N / 10;   // Matrix медленнее - меньше повторов

  volatile Real sink = REAL_ZERO; // страховка от выбрасывани€ оптимизатором
  Real acc;

  printf( "  %-46s %10s\n", "operation (3x3)", "ns/op" );

  // ---------------- умножение ----------------
  acc = REAL_ZERO;
  auto t1 = Clock::now();
  for ( long long i = 0; i < N; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Mat3 c = pool.pa[k] * pool.pb[k];
    acc += c.m[4];
  }
  auto t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Mat3:   c = a * b", nsPerOp( t1, t2, N ) );

  acc = REAL_ZERO;
  t1 = Clock::now();
  for ( long long i = 0; i < NM; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Matrix c = pool.qa[k] * pool.qb[k];
    acc += c.get( 1, 1 );
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Matrix: c = a * b", nsPerOp( t1, t2, NM ) );

  // ---------------- инверси€ ----------------
  acc = REAL_ZERO;
  t1 = Clock::now();
  for ( long long i = 0; i < N; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Mat3 inv = Mat3::zero();
    pool.pa[k].tryInverse( inv );
    acc += inv.m[4];
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Mat3:   tryInverse", nsPerOp( t1, t2, N ) );

  acc = REAL_ZERO;
  t1 = Clock::now();
  for ( long long i = 0; i < NM; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Matrix inv = pool.qa[k].inverse3x3();
    acc += inv.get( 1, 1 );
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Matrix: inverse3x3", nsPerOp( t1, t2, NM ) );

  // ---------------- решение A*x = b ----------------
  acc = REAL_ZERO;
  t1 = Clock::now();
  for ( long long i = 0; i < N; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Vector3 x;
    pool.pa[k].trySolve( Vector3( 1, 2, 3 ), x );
    acc += x.y;
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Mat3:   trySolve (cofactors)   ", nsPerOp( t1, t2, N ) );

  acc = REAL_ZERO;
  t1 = Clock::now();
  for ( long long i = 0; i < N; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Vector3 x;
    pool.pspd[k].trySolveSPD( Vector3( 1, 2, 3 ), x );
    acc += x.y;
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Mat3:   trySolveSPD (Choletsky)", nsPerOp( t1, t2, N ) );

  acc = REAL_ZERO;
  t1 = Clock::now();
  for ( long long i = 0; i < N; ++i )
  {
    int k = (int)(i & (POOL - 1));
    Vector3 x;
    pool.pspd[k].trySolveLDLT( Vector3( 1, 2, 3 ), x );
    acc += x.y;
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Mat3:   trySolveLDLT           ", nsPerOp( t1, t2, N ) );

  acc = REAL_ZERO;
  Matrix bcol( 3, 1 ), xcol( 3, 1 );
  bcol.setAt( 0, 0, 1 );
  bcol.setAt( 1, 0, 2 );
  bcol.setAt( 2, 0, 3 );
  t1 = Clock::now();
  for ( long long i = 0; i < NM; ++i )
  {
    int k = (int)(i & (POOL - 1));
    pool.qspd[k].trySolveSPD_Cholesky( bcol, xcol );
    acc += xcol.get( 1, 0 );
  }
  t2 = Clock::now();
  sink = sink + acc;
  printf( "  %-46s %9.1f\n", "Matrix: trySolveSPD_Cholesky", nsPerOp( t1, t2, NM ) );

  (void)sink;
}

