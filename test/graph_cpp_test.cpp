#include <zm/zm_rrt.h>
#include <zm/zm_gng.h>

static bool goal_check(zVec v, void *)
{
  return zVecElemNC(v,0) > 4 && zVecElemNC(v,1) > 4;
}

void assert_rrt()
{
  zVec min, max, start, wrong;
  zVecList path;
  double cost;
  bool result, result_bound = false, result_eps = false;

  min = zVecCreateList( 2, -5.0, -5.0 );
  max = zVecCreateList( 2,  5.0,  5.0 );
  start = zVecCreateList( 2, -4.0, -4.0 );
  wrong = zVecAlloc( 3 );
  zRRT rrt{ min, max, 0.5, NULL, NULL, NULL, goal_check };
  result = rrt.findPath( start, 0, NULL, &path, &cost ) && !zListIsEmpty( &path ) &&
    goal_check( zListHead(&path)->data, NULL ) && zVecEqual( zListTail(&path)->data, start, zTOL ) && cost > 0;
  zVecListDestroy( &path );
  zAssert( C++::zRRT (findPath), result );
  rrt.init( min, max, 0.5, NULL, NULL, NULL, goal_check );
  result = zListIsEmpty( &rrt.slist ) && rrt.findPathOpt( start, 500, NULL, &path, &cost ) && !zListIsEmpty( &path );
  zVecListDestroy( &path );
  rrt.destroy();
  rrt.destroy();
  zAssert( C++::zRRT (init + findPathOpt + destroy), result && zListIsEmpty( &rrt.slist ) );
  try{ zRRT r{ min, wrong, 0.5 }; } catch( std::invalid_argument & ){ result_bound = true; }
  try{ zRRT r{ min, max, 0 }; } catch( std::invalid_argument & ){ result_eps = true; }
  zAssert( C++::zRRT (invalid), result_bound && result_eps );
  zVecFreeAtOnce( 4, min, max, start, wrong );
}

void assert_gng()
{
  zVecList points;
  zVec v;
  bool result = true, result_dim = false;

  zListInit( &points );
  v = zVecAlloc( 2 );
  for(int i=0; i<200; i++ ){
    zVecSetElemList( v, zRandF(0,1), zRandF(0,1) );
    zVecListInsertHead( &points, v );
  }
  zGNG gng{ 2, NULL, &points };
  gng.setBatchTrialSize( 10 );
  for(int i=0; i<100; i++ )
    if( !gng.update( &points ) ) result = false;
  result = result && zListSize( &gng.unitlist ) > 2 && !zListIsEmpty( &gng.edgelist );
  zAssert( C++::zGNG (update), result );
  result = gng.destroy() && zListIsEmpty( &gng.unitlist ) && !gng._v && gng.destroy();
  result = result && gng.init( 2, NULL, &points ) && zListSize( &gng.unitlist ) == 2;
  zAssert( C++::zGNG (destroy + init), result );
  try{ zGNG g{ 0, NULL, &points }; } catch( std::invalid_argument & ){ result_dim = true; }
  zAssert( C++::zGNG (invalid), result_dim );
  zVecListDestroy( &points );
  zVecFree( v );
}

int main()
{
  zRandInit();
  assert_rrt();
  assert_gng();
  return 0;
}
