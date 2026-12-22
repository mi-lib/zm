#include <zm/zm_vec_data.h>

#define N 4

void assert_vec_data(zVec v[])
{
  zVecAddrList list;
  zVec vp;
  int i;
  bool result;

  {
    zVecData data;
    result = data.isEmpty() && !data.add( v[0] ) && data.initList() && data.isEmpty();
    for( i=0; i<N; i++ ) result = result && data.add( v[i] );
    result = result && data.size() == N && data.initArray( 3, N ) && data.isEmpty() && data.capacity() == N; /* list is destroyed */
    for( i=0; i<N; i++ ) result = result && data.add( v[i] );
    data.rewind();
    for( i=0; ( vp = data.fetch() ); i++ ) result = result && vp != v[i] && zVecEqual( vp, v[i], zTOL );
    result = result && i == N;
  } /* array is destroyed */
  zAssert( C++::zVecData (owned set + destructor), result );

  zListInit( &list );
  for( i=0; i<N; i++ ) zVecAddrListInsertHead( &list, v[i] );
  {
    zVecData data( &list ), addr;
    zVec nn;
    result = data.size() == N && !data.add( v[0] ) && data.nearestNeighbor( v[1], &nn ) == 0 && nn == v[1];
    result = result && addr.initAddrList() && addr.add( v[2] ) && ( addr.rewind(), addr.peek() == v[2] );
    result = result && addr.assignAddrList( &list ) && addr.size() == N && !addr.ownsVectors();
  } /* nothing is freed by data, and the list cells are freed by addr */
  result = result && zListSize(&list) == N;
  zVecAddrListDestroy( &list );
  zAssert( C++::zVecData (referred set + address list), result );
}

void assert_vec_data_tree(zVec v[])
{
  zVecTree tree( 2 ), *node;
  zVecData data, data2;
  zVec nn;
  int i;
  bool result;

  data.initList();
  for( i=0; i<N; i++ ) data.add( v[i] );
  result = data.toTree( &tree ) == &tree && data2.initAddrList() && data2.addTree( &tree ) && data2.size() == N;
  for( i=0; i<N; i++ ){
    tree.nearestNeighbor( v[i], &node );
    result = result && data2.nearestNeighbor( v[i], &nn ) == 0 && nn == node->v;
  }
  zAssert( C++::zVecData (toTree + addTree), result );
}

void assert_vec_data_add_to_tree(zVec v[])
{
  zVecTree tree, *node;
  zVecData data1, data2;
  int i;
  bool result;

  data1.initAddrList();
  data2.initAddrList();
  for( i=0; i<N/2; i++ ) data1.add( v[i] );
  for( ; i<N; i++ ) data2.add( v[i] );
  result = data1.toTree( &tree ) == &tree && data2.addToTree( &tree ) == &tree;
  for( i=0; i<N; i++ )
    result = result && tree.nearestNeighbor( v[i], &node ) == 0 && zVecEqual( node->v, v[i], zTOL ) && node->v != v[i];
  zAssert( C++::zVecData (toTree + addToTree), result );
}

int main()
{
  zVec v[N];
  int i;

  zRandInit();
  for( i=0; i<N; i++ ) v[i] = zVecCreateList( 3, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  assert_vec_data( v );
  assert_vec_data_tree( v );
  assert_vec_data_add_to_tree( v );
  for( i=0; i<N; i++ ) zVecFree( v[i] );
  return 0;
}
