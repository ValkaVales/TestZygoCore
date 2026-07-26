#include "common_test_helpers.h"
#include <stdio.h>
#include <cmath>


int checks_run    = 0;
int checks_failed = 0;

void section( char const * name )
{
  printf( "\n%s\n", name );
}

void check( bool ok, char const * what )
{
  ++checks_run;
  if ( !ok ) ++checks_failed;
  printf( "  [%s] %s\n", ok ? "PASS" : "FAIL", what );
}

void checkNear( double got, double expected, double rel_tol, char const * what )
{
  double const scale = std::max( std::abs( expected ), 1e-12 );
  double const err   = std::abs( got - expected ) / scale;

  ++checks_run;
  bool const ok = ( err <= rel_tol );
  if ( !ok ) ++checks_failed;

  printf( "  [%s] %-52s got %12.6g  expected %12.6g  (%.3f%%)\n",
    ok ? "PASS" : "FAIL", what, got, expected, err * 100.0 );
}

