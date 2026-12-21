#include <zm/zm_graph_gng.h>

/* check the structure of the network: no isolated units, no self-loops nor duplicate edges,
 * ages of edges not more than the lifetime, and finite reference vectors. */
bool check_structure(zGNG *gng)
{
  zGNGUnit *unit;
  zGNGEdge *edge;
  zGraphHalf *h1, *h2;

  zGraphForEachNode( &gng->graph, zGNGUnit, unit ){
    if( zGraphNodeDegree( unit ) == 0 || !zVecIsFinite( unit->data.v ) ) return false;
    /* duplicate edges */
    zGraphNodeForEachOut( unit, h1 ){
      for( h2=zListCellNext(h1); h2!=zListRoot(&zGraphNodeBase(unit)->out); h2=zListCellNext(h2) )
        if( zGraphOutNeighbor( h1, zGNGUnit ) == zGraphOutNeighbor( h2, zGNGUnit ) ) return false;
      zGraphNodeForEachIn( unit, h2 )
        if( zGraphOutNeighbor( h1, zGNGUnit ) == zGraphInNeighbor( h2, zGNGUnit ) ) return false;
    }
    zGraphNodeForEachIn( unit, h1 )
      for( h2=zListCellNext(h1); h2!=zListRoot(&zGraphNodeBase(unit)->in); h2=zListCellNext(h2) )
        if( zGraphInNeighbor( h1, zGNGUnit ) == zGraphInNeighbor( h2, zGNGUnit ) ) return false;
  }
  zGraphForEachEdge( &gng->graph, zGNGEdge, edge )
    if( zGraphEdgeTail( edge, zGNGUnit ) == zGraphEdgeHead( edge, zGNGUnit ) || edge->data.age > gng->lifetime ) return false;
  return true;
}

/* a sampler that always generates the same vector */
zVec same_sampler(zVec v, void *util){ return zVecCopy( (zVec)util, v ); }

void assert_gng(void)
{
  zGNG gng;
  zVecData points, empty;
  zVec v;
  int i;
  bool result_update = true, result_structure = true;

  zVecDataInitArray( &points, 2, 500 );
  v = zVecAlloc( 2 );
  for( i=0; i<500; i++ ){
    zVecSetElemList( v, zRandF(-1,1), zRandF(-1,1) );
    if( zVecSqrNorm( v ) > 0.25 ) zVecDataAdd( &points, v ); /* a square with a hole */
  }
  zVecFree( v );
  zGNGInit( &gng, 2, NULL, &points );
  zGNGSetBatchTrialSize( &gng, 10 );
  for( i=0; i<300; i++ ){
    if( !zGNGUpdate( &gng, &points ) ) result_update = false;
    if( !check_structure( &gng ) ) result_structure = false;
  }
  zAssert( zGNGUpdate, result_update && zGNGUnitNum( &gng ) > 2 && zGNGEdgeNum( &gng ) > 0 );
  zAssert( zGNGUpdate (structure of the network), result_structure );
  zGNGDestroy( &gng );
  zAssert( zGNGDestroy, zGNGUnitNum( &gng ) == 0 && zGNGEdgeNum( &gng ) == 0 && !gng._v );
  zGNGDestroy( &gng );
  zVecDataDestroy( &points );
  /* empty set of samples and a set of the same vectors */
  zVecDataInitList( &empty );
  zEchoOff();
  result_update = !zGNGInit( &gng, 2, NULL, &empty ) && !gng._v;
  v = zVecCreateList( 2, 1.0, 2.0 );
  for( i=0; i<3; i++ ) zVecDataAdd( &empty, v );
  result_update = result_update && _zGNGInit( &gng, 2, NULL, &empty ) == ZM_GNG_INIT_SAMPLE_ERROR && !gng._v;
  result_update = result_update && _zGNGInit( &gng, 2, same_sampler, v ) == ZM_GNG_INIT_SAMPLE_ERROR && !gng._v;
  zEchoOn();
  zVecSetElemList( v, 1.0, 2.5 );
  zVecDataAdd( &empty, v );
  result_update = result_update && zGNGInit( &gng, 2, NULL, &empty ) && zGNGUnitNum( &gng ) == 2;
  zGNGDestroy( &gng );
  zAssert( zGNGInit (insufficient samples), result_update );
  zVecDataDestroy( &empty );
  zVecFree( v );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_gng();
  return EXIT_SUCCESS;
}
