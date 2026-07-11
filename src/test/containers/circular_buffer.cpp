#include "circular_buffer.h"
#include <zygo/containers/circular_buffer/circular_buffer.h>
#include <zygo/containers/circular_buffer/circular_buffer_for_objects.h>
#include <cstdio>
#include <memory>
#include <string>
#include <cmath>
#include <type_traits>


using namespace zygo;

static int passed = 0;
static int fails = 0;
//#define CHECK(cond) do { if(cond) { printf("test passed %s\n", #cond); ++passed; } else { printf("FAIL line %d: %s\n", __LINE__, #cond); ++fails; } } while(0)
#define CHECK(cond) do { if(cond) { ++passed; } else { printf("FAIL line %d: %s\n", __LINE__, #cond); ++fails; } } while(0)


void testCircularBufferNumeric_SumAverageOverwrite()
{
  CircularBuffer<int> b( 3 );
  CHECK( b.isEmpty() && b.size() == 0 && b.capacity() == 3 );
  b.push(10); b.push(20); b.push(30);
  CHECK( b.isFull() && b.totalSum() == 60 );
  CHECK( b.front() == 10 && b.back() == 30 );
  CHECK( b[0] == 10 && b[1] == 20 && b[2] == 30 );
  CHECK( std::abs( b.getAverage() - 20.0 ) < 1e-12 );

  b.push(40); // overwrites 10
  CHECK( b.isFull() && b.totalSum() == 90 );        // 20+30+40
  CHECK( b.front() == 20 && b.back() == 40 );
  CHECK( b[0] == 20 && b[1] == 30 && b[2] == 40 );

  int popped;
  CHECK( b.tryPop( popped ) && popped == 20 && b.totalSum() == 70 );
  b.set( 0, 100 ); // was 30 -> 100
  CHECK( b.totalSum() == 140 && b[0] == 100 );
}

void testCircularBufferNumeric_FullUnifiedPush_acrossManyWraps()
{
  CircularBuffer<int> b( 4 );
  long long ref_sum = 0; int ref[4]; int n = 0;
  for ( int v = 1; v <= 1000; ++v )
  {
    b.push( v );
    // модель: последние min(4, v) значений
    if ( n < 4 ) { ref[n++] = v; } else { ref[0]=ref[1]; ref[1]=ref[2]; ref[2]=ref[3]; ref[3]=v; }
    ref_sum = 0; for ( int i = 0; i < n; ++i ) ref_sum += ref[i];
    CHECK( (long long)b.totalSum() == ref_sum );
  }
  for ( int i = 0; i < n; ++i ) CHECK( b[i] == ref[i] );
}

void testCircularBufferNumeric_floatWithDoubleAccumulator()
{
  static_assert( std::is_same_v<CircularBuffer<float>::SumType, double>, "float must accumulate in double" );
  static_assert( std::is_same_v<CircularBuffer<int>::SumType, std::int64_t>, "" );
  static_assert( std::is_same_v<CircularBuffer<unsigned>::SumType, std::uint64_t>, "" );

  CircularBuffer<float> b( 100 );
  double naive = 0;
  for ( int i = 0; i < 100000; ++i )
  {
    float v = 0.1f * (float)(i % 7) + 0.001f * (float)(i % 13);
    if ( b.isFull() ) naive -= (double)b.front();
    b.push( v );
    naive += (double)v;
  }
  // с double-аккумул€тором дрейф крошечный; с float был бы заметным
  CHECK( std::abs( (double)b.totalSum() - naive ) < 1e-6 );
}


// -------------------------------------------------------------------------------------------- Objects
void testCircularBufferObjects_get()
{
  CircularBufferForObjects<std::string> b( 3 );
  b.push( "a" ); b.push( "b" ); b.push( "c" );
  const auto& cb = b;
  // до фикса const-верси€ возвращала не тот элемент (curPhysIndex вместо index)
  CHECK( cb.get(0) == "a" && cb.get(1) == "b" && cb.get(2) == "c" );
  CHECK( cb[0] == "a" && cb[1] == "b" && cb[2] == "c" );
  CHECK( cb.front() == "a" && cb.back() == "c" );
  // согласованность const и не-const доступа
  for ( CircularBufferBase::SizeType i = 0; i < b.size(); ++i )
    CHECK( b.get(i) == cb.get(i) );
}

void testCircularBufferObjects_overwrite()
{
  CircularBufferForObjects<std::string> b( 2 );
  b.push( "x" ); b.push( "y" );
  CHECK( b.isFull() );
  std::string& ref = b.emplace( 3, 'z' ); // "zzz", вытесн€ет "x"
  CHECK( ref == "zzz" && b.front() == "y" && b.back() == "zzz" );
  CHECK( b.pop() == "y" && b.pop() == "zzz" && b.isEmpty() );
  CHECK( !b.tryPop().has_value() );
}

void testCircularBufferObjects_moveOnly()
{
  CircularBufferForObjects<std::unique_ptr<int>> b( 3 );
  b.push( std::make_unique<int>(1) );
  b.push( std::make_unique<int>(2) );
  CHECK( *b.front() == 1 && *b.back() == 2 );
  auto p = b.pop();
  CHECK( *p == 2 || *p == 1 ); // FIFO: pop даЄт front == 1
  CHECK( *p == 1 );
}

void testCircularBufferObjects_moveWholeBuffer()
{
  CircularBufferForObjects<std::unique_ptr<int>> b1( 3 );
  b1.push( std::make_unique<int>(7) );
  b1.push( std::make_unique<int>(8) );
  auto b2 = std::move( b1 );
  CHECK( b2.size() == 2 && *b2.front() == 7 );
  CHECK( b1.isEmpty() && b1.size() == 0 ); // источник Ч валидный пустой буфер
}

void testCircularBufferObjects_moveLeavesSourceEmpty()
{
  CircularBuffer<int> a( 4 ); a.push(1); a.push(2);
  CircularBuffer<int> c = std::move( a );
  CHECK( c.size() == 2 && c.totalSum() == 3 );
  CHECK( a.isEmpty() );
}

void testCircularBufferObjects_capacityEdgeCase()
{
  CircularBuffer<int> b( 1 );
  b.push(5); CHECK( b.isFull() && b.front() == 5 );
  b.push(9); CHECK( b.isFull() && b.front() == 9 && b.totalSum() == 9 );
  CHECK( b.pop() == 9 && b.isEmpty() );
}

// -------------------------------------------------------------------------------------------- All
void testCircularBufferAll()
{
  testCircularBufferNumeric_SumAverageOverwrite();
  testCircularBufferNumeric_FullUnifiedPush_acrossManyWraps();
  testCircularBufferNumeric_floatWithDoubleAccumulator();

  testCircularBufferObjects_get();
  testCircularBufferObjects_overwrite();
  testCircularBufferObjects_moveOnly();
  testCircularBufferObjects_moveWholeBuffer();
  testCircularBufferObjects_moveLeavesSourceEmpty();
  testCircularBufferObjects_capacityEdgeCase();
}

