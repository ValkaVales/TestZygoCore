#pragma once

#include <robots/platform/robot_dog_sim.h>


struct TestRobotDogWalk_Params
{
  int substeps = 2;
  int iterations = 100;
  int position_iterations = 10;

  double dt = 0.005;
  double T = 20.0;
  double t0 = 3.0;

  bool reduced = false;
  bool early_out = true;
  bool warm = true;
  bool jump = false;

  DogGaitType gait = DogGaitType::WALK1;
};


int testRobotDogWalk( TestRobotDogWalk_Params const& params );

