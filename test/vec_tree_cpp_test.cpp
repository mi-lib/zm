#include <zm/zm_vec.h>

#define DIM    3
#define N_NODE 500

void assert_vec_tree()
{
  zVecList list;
  zVecTree tree( DIM ), *node;
  zVec v, nn;
  bool result = true, result_dim = false;

  zListInit( &list );
  v = zVecAlloc( DIM );
  for(int i=0; i<N_NODE; i++ ){
    zVecRandUniform( v, -10, 10 );
    if( !tree.add( v ) ) result = false;
    zVecListInsertHead( &list, v );
  }
  for(int i=0; i<100; i++ ){
    zVecRandUniform( v, -12, 12 );
    if( tree.nearestNeighbor( v, &node ) != zVecListNN( &list, v, &nn ) || !zVecMatch( node->v, nn ) ) result = false;
  }
  zAssert( C++::zVecTree (add + nearestNeighbor), result );
  zVecTree moved( std::move( tree ) );
  result = !tree.v && !tree.vmin && tree.nearestNeighbor( v, &node ) == HUGE_VAL && !node &&
    moved.nearestNeighbor( v, &node ) == zVecListNN( &list, v, &nn ) && node;
  zVecTree empty;
  result = result && empty.nearestNeighbor( v, &node ) == HUGE_VAL && !node;
  result = result && moved.init( DIM ) && moved.nearestNeighbor( v, &node ) == HUGE_VAL && moved.add( v ) == &moved;
  moved.destroy();
  moved.destroy();
  result = result && !moved.vmin && !moved.v;
  zAssert( C++::zVecTree (move + init + destroy), result );
  try{ zVecTree t( 0 ); } catch( std::invalid_argument & ){ result_dim = true; }
  zAssert( C++::zVecTree (invalid), result_dim );
  zVecFree( v );
  zVecListDestroy( &list );
}

int main()
{
  zRandInit();
  assert_vec_tree();
  return 0;
}
