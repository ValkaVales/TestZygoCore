#include "test_pid.h"
#include <zygo/control/pid/pid.h>
#include "../common_test_helpers.h"

#include <cstdio>
#include <cmath>
#include <random>

// zygo::PidController - unit tests.
//
//   g++ -std=c++17 -O2 -I<zygo root> pid_unit_tests.cpp <zygo sources> -o pid_tests
//
// Sections:
//   1  sign convention and basic convergence
//   2  integral windup against a saturated actuator      <- the one that matters
//   3  gains do not depend on the loop rate
//   4  reset()
//   5  derivative kick on a setpoint step
//   6  derivative smoothing against a noisy measurement


// ------------------------------------------------------------------ the PREVIOUS PID
// Kept verbatim so the before/after numbers below are real, not asserted.
struct OldPid
{
  double p, d, d2, i;
  double ad = 0.0, ad_eps = 1e-7;
  double integral_error = 0.0, prev_error = 0.0, prev_derivative = 0.0;
  bool first = true;

  OldPid( double p, double d, double d2, double i ) : p(p), d(d), d2(d2), i(i) {}

  double calc1( double cur_error, double dt )
  {
    double derivative       = ( cur_error - prev_error ) / dt;
    double delta_derivative = derivative - prev_derivative;

    prev_error      = cur_error;
    prev_derivative = derivative;

    if ( first )
    {
      first = false;
      derivative = 0.0; delta_derivative = 0.0; prev_derivative = 0.0;
    }

    double speed_to_goal = derivative / dt;
    double adaptive = 0.0;
    if ( std::abs( cur_error ) > ad_eps )
      adaptive = speed_to_goal / std::abs( cur_error );

    integral_error += cur_error * dt;

    return -p * cur_error - d * derivative - d2 * delta_derivative
      -i * integral_error - ad * adaptive;
  }
};

// ------------------------------------------------------------------ the plant
// A velocity-commanded axis with a hard actuator limit: x' = clamp(u, +/-u_max).
// The simplest plant that winds a PI controller up, and the closest thing to a joint
// whose motor runs out of torque.
struct Plant
{
  double x = 0.0;
  double u_max = 1e30;

  double step( double u, double dt )
  {
    double c = u;
    if ( c >  u_max ) c =  u_max;
    if ( c < -u_max ) c = -u_max;
    x += c * dt;
    return x;
  }
};


// =====================================================================================
void testPidBasics()
{
  section( "1) sign convention and convergence" );

  PidController pid( 2.0, 0.0, 0.0, 0.0 );

  check( pid.calc1(  1.0, 0.01 ) < 0.0, "a positive error produces a negative output" );

  pid.reset();
  check( pid.calc1( -1.0, 0.01 ) > 0.0, "a negative error produces a positive output" );

  // P-only against the integrator plant must converge to the setpoint.
  pid.reset();
  Plant plant;
  double const target = 1.0;

  for ( int s = 0; s < 2000; ++s )
    plant.step( pid.calc1( plant.x - target, 0.01 ), 0.01 );

  printf( "     P-only settles at %.6f (target %.1f)\n", plant.x, target );
  check( std::abs( plant.x - target ) < 1e-3, "P-only converges to the setpoint" );
}


// =====================================================================================
void testPidWindup()
{
  section( "2) integral windup against a saturated actuator" );

  double const dt = 0.01, target = 1.0, u_max = 0.2;
  int const steps = 1500;

  auto runOld = [&] () -> double
    {
      OldPid pid( 1.0, 0.0, 0.0, 2.0 );
      Plant plant; plant.u_max = u_max;
      double worst = 0.0;
      for ( int s = 0; s < steps; ++s )
      {
        plant.step( pid.calc1( plant.x - target, dt ), dt );
        worst = std::max( worst, plant.x - target );
      }
      return worst;
    };

  auto runNew = [&] ( bool declare_limit ) -> double
    {
      PidController pid( 1.0, 0.0, 0.0, 2.0 );
      if ( declare_limit ) pid.setOutputLimit( u_max );
      Plant plant; plant.u_max = u_max;
      double worst = 0.0;
      for ( int s = 0; s < steps; ++s )
      {
        plant.step( pid.calc1( plant.x - target, dt ), dt );
        worst = std::max( worst, plant.x - target );
      }
      return worst;
    };

  double old_over  = runOld();
  double new_over  = runNew( true );
  double none_over = runNew( false );

  printf( "     actuator limited to %.1f, setpoint step to %.1f - peak overshoot:\n", u_max, target );
  printf( "       previous PID                      : %7.1f %% of the step\n", old_over * 100.0 );
  printf( "       new PID, no limit declared        : %7.1f %%\n", none_over * 100.0 );
  printf( "       new PID, setOutputLimit(%.1f)      : %7.1f %%\n", u_max, new_over * 100.0 );

  check( old_over > 0.30, "the previous PID really does wind up (>30% overshoot)" );
  check( new_over < old_over * 0.25, "anti-windup removes most of the overshoot" );
  check( new_over < 0.10, "overshoot stays under 10% of the step" );

  // The integral term must not be able to exceed the cap when one is declared.
  {
    PidController pid( 1.0, 0.0, 0.0, 2.0 );
    pid.setIntegralTermLimit( 0.15 );
    Plant plant; plant.u_max = u_max;

    double worst_i = 0.0;
    for ( int s = 0; s < steps; ++s )
    {
      plant.step( pid.calc1( plant.x - target, dt ), dt );
      worst_i = std::max( worst_i, (double)std::abs( (double)pid.integralTerm() ) );
    }
    printf( "     setIntegralTermLimit(0.15): peak |I term| = %.4f\n", worst_i );
    check( worst_i <= 0.15 * ( 1.0 + 1e-5 ), "the I term never exceeds its declared cap" );
  }

  // Saturation must be reported, and must clear once the controller catches up.
  {
    PidController pid( 1.0, 0.0, 0.0, 2.0 );
    pid.setOutputLimit( u_max );
    Plant plant; plant.u_max = u_max;

    bool saw_saturated = false;
    for ( int s = 0; s < steps; ++s )
    {
      plant.step( pid.calc1( plant.x - target, dt ), dt );
      if ( pid.isSaturated() ) saw_saturated = true;
    }
    check( saw_saturated,        "isSaturated() reports the saturated phase" );
    check( !pid.isSaturated(),   "isSaturated() clears once it settles" );
  }
}


// =====================================================================================
void testPidRateIndependence()
{
  section( "3) gains do not depend on the loop rate" );

  // A mass with a force input - i.e. a joint, not the integrator used above. On an
  // integrator plant the D2 term closes an algebraic loop and any real D2 gain diverges;
  // the previous PID only survived it because its D2 was effectively dt times smaller,
  // which is exactly the units bug being fixed here.
  struct Mass
  {
    double x = 0.0, v = 0.0;
    void step( double u, double dt ) { v += u * dt; x += v * dt; }
  };

  double const target = 1.0;
  double const total_time = 3.0;

  auto runNew = [&] ( double dt ) -> double
    {
      PidController pid( 4.0, 3.0, 0.05, 0.0 );
      pid.setAdaptiveD( 0.02, 1e-3 );
      Mass m;
      int steps = (int)( total_time / dt + 0.5 );
      for ( int s = 0; s < steps; ++s )
        m.step( pid.calc1( m.x - target, dt ), dt );
      return m.x;
    };

  auto runOld = [&] ( double dt ) -> double
    {
      OldPid pid( 4.0, 3.0, 0.05, 0.0 );
      pid.ad = 0.02; pid.ad_eps = 1e-3;
      Mass m;
      int steps = (int)( total_time / dt + 0.5 );
      for ( int s = 0; s < steps; ++s )
        m.step( pid.calc1( m.x - target, dt ), dt );
      return m.x;
    };

  double n10 = runNew( 0.010 ), n1 = runNew( 0.001 );
  double o10 = runOld( 0.010 ), o1 = runOld( 0.001 );

  printf( "     same gains, 10 ms vs 1 ms loop, position after 3 s (target 1.0):\n" );
  printf( "       previous PID: %12.6f vs %12.6f   (differ by %.3g)\n", o10, o1, std::abs( o10 - o1 ) );
  printf( "       new PID     : %12.6f vs %12.6f   (differ by %.3g)\n", n10, n1, std::abs( n10 - n1 ) );

  check( std::abs( o10 - o1 ) > 1e-3, "the previous PID really was rate dependent" );
  check( std::abs( n10 - n1 ) < std::abs( o10 - o1 ) * 0.2,
    "changing the loop rate no longer changes the response" );
  check( std::abs( n10 - n1 ) < 1e-3, "the two rates agree to better than 1e-3" );
}


// =====================================================================================
void testPidReset()
{
  section( "4) reset()" );

  PidController pid( 1.0, 0.5, 0.0, 3.0 );

  for ( int s = 0; s < 200; ++s )
    pid.calc1( 1.0, 0.01 );

  double wound_up = pid.integralTerm();
  check( std::abs( wound_up ) > 1e-3, "the integral really did accumulate" );

  pid.reset();

  check( pid.integralTerm() == 0.0, "reset() clears the integral" );
  check( pid.lastOutput()   == 0.0, "reset() clears the last output" );
  check( !pid.isSaturated(),        "reset() clears the saturation flag" );

  // After a reset the first call must behave like a first call: no derivative spike.
  PidController fresh( 1.0, 0.5, 0.0, 3.0 );
  double a = fresh.calc1( 1.0, 0.01 );
  double b = pid  .calc1( 1.0, 0.01 );

  printf( "     first output after reset %.6f vs a fresh controller %.6f\n", b, a );
  check( std::abs( a - b ) < 1e-12, "a reset controller is indistinguishable from a fresh one" );
}


// =====================================================================================
void testPidDerivativeKick()
{
  section( "5) derivative kick on a setpoint step" );

  double const dt = 0.01;

  // Hold a steady measurement, then jump the setpoint. The measurement did not move, so
  // nothing physical happened - only the error changed.
  PidController err_based ( 1.0, 10.0, 0.0, 0.0 );
  PidController meas_based( 1.0, 10.0, 0.0, 0.0 );

  double const measurement = 0.0;

  for ( int s = 0; s < 50; ++s )
  {
    err_based .calc1( 0.0 - measurement, dt );
    meas_based.calc ( 0.0, measurement, dt );
  }

  double kick_err  = err_based .calc1( 1.0 - measurement, dt );
  double kick_meas = meas_based.calc ( 1.0, measurement, dt );

  printf( "     setpoint 0 -> 1 with the measurement unchanged:\n" );
  printf( "       calc1() (derivative of the error)      : %10.2f\n", kick_err );
  printf( "       calc()  (derivative of the measurement): %10.2f\n", kick_meas );

  check( std::abs( kick_err ) > 100.0, "calc1() does spike on a setpoint step (D * step / dt)" );
  check( std::abs( kick_meas ) < 2.0,  "calc() does not spike - no derivative kick" );

  // But calc() must still react to real motion of the measurement.
  {
    PidController pid( 0.0, 10.0, 0.0, 0.0 );
    pid.calc( 0.0, 0.0, dt );
    double out = pid.calc( 0.0, 0.1, dt ); // the measurement moved by 0.1 in 10 ms

    printf( "     measurement moves 0.1 in 10 ms -> D output %.2f\n", out );
    check( std::abs( out ) > 1.0, "calc() still responds to real measurement motion" );
  }
}


// =====================================================================================
void testPidDerivativeSmoothing()
{
  section( "6) derivative smoothing against a noisy measurement" );

  double const dt = 0.001;
  std::mt19937 rng( 42 );
  std::normal_distribution<double> noise( 0.0, 1e-4 ); // +/-0.1 mm-ish encoder noise

  double mean_out = 0.0;

  auto runWith = [&] ( double tau ) -> double
    {
      std::mt19937 r( 42 );
      std::normal_distribution<double> n( 0.0, 1e-4 );

      PidController pid( 0.0, 1.0, 0.0, 0.0 ); // D only, so the output IS the derivative term
      pid.setDerivativeSmoothingTime( tau );

      double sum_sq = 0.0, sum = 0.0;
      int    count  = 0;

      for ( int s = 0; s < 3000; ++s )
      {
        double ramp = s * dt * 0.1;      // a clean 0.1 units/s ramp ...
        double measured = ramp + n( r ); // ... seen through a noisy sensor

        double out = pid.calc1( -measured, dt );

        // Deviation from the true slope - the signal itself is the 0.1 we want to keep.
        if ( s > 500 ) { double err = out - 0.1; sum_sq += err * err; sum += out; ++count; }
      }
      mean_out = sum / count;
      return std::sqrt( sum_sq / count );
    };

  (void)noise; (void)rng;

  double raw      = runWith( 0.0   );
  double smoothed = runWith( 0.010 );

  printf( "     D-term noise (RMS deviation from the true 0.1/s slope):\n" );
  printf( "       no smoothing      : %8.4f\n", raw );
  printf( "       tau = 10 ms       : %8.4f   (%.1fx quieter)\n", smoothed, raw / smoothed );

  check( raw > 0.05, "differentiating raw noise really is that loud" );
  check( smoothed < raw * 0.2, "smoothing cuts the noise by at least 5x" );
  printf( "       smoothed mean output %.5f  (true slope 0.1)\n", mean_out );
  check( std::abs( mean_out - 0.1 ) < 0.005, "and still tracks the true 0.1/s slope" );
}


void testPidAll()
{
  testPidBasics();
  testPidWindup();
  testPidRateIndependence();
  testPidReset();
  testPidDerivativeKick();
  testPidDerivativeSmoothing();
}
