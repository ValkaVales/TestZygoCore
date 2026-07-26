#pragma once

#include <zygo/physics/body/articulated_body.h>

using namespace zygo;


void section( char const* name );
void check( bool ok, char const* what );
void checkNear( double got, double expected, double rel_tol, char const* what );


// Gives access to the assembly build phases.
class Rig : public phys::ArticulatedBody
{
public:
  explicit Rig( phys::PhysicsWorld * w ) : phys::ArticulatedBody( w ) {}

  void build() { rebuildPhysicalParameters_afterAllBodiesCreating(); }
  void done()  { finishInitializing(); }
};

