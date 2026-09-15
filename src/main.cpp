#include "test/containers/circular_buffer.h"
#include "test/matrix/test_mat3.h"
#include "test/physics/test_shape_inertia.h"
#include "test/physics/test_momentum.h"
#include "test/physics/test_terrain.h"
#include "test/physics/solver/reduced_solver_selftest.h"
#include "test/physics/solver/robot_dog/walk_benchmark.h"
#include "test/control/test_pid.h"

void testPhysicsAll()
{
/*
  testShapeInertia();
  testConservation();

  testRestingOnGround();
  testSpeculativeContacts();
  testSpinFriction();
  testSleep();
*/

  testSolver();

  TestRobotDogWalk_Params params;
  testRobotDogWalk( params );

  params.reduced = true;
  params.iterations = 10;
  testRobotDogWalk( params );
}

int main()
{
  //testCircularBufferAll();

  //testMat3VsMatrix_correctness();
  //testMat3VsMatrix_speed();

  testPhysicsAll();

  //testPidAll();

  return 0;
}
