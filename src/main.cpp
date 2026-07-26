#include "test/containers/circular_buffer.h"
#include "test/matrix/test_mat3.h"
#include "test/physics/test_shape_inertia.h"
#include "test/physics/test_momentum.h"
#include "test/physics/test_terrain.h"


int main()
{
  //testCircularBufferAll();

  //testMat3VsMatrix_correctness();
  //testMat3VsMatrix_speed();

  testShapeInertia();
  testConservation();

  testRestingOnGround();
  testSpeculativeContacts();
  testSpinFriction();
  testSleep();


  return 0;
}
