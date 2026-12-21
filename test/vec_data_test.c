#include <zm/zm_vec_data.h>

#define N 5

static bool check_order(zVecData *data, zVec v[], int n, bool same_address)
{
  zVec vp;
  int i = 0;

  zVecDataRewind( data );
  if( zVecDataSize( data ) != n ) return false;
  while( ( vp = zVecDataPeek( data ) ) ){
    if( i >= n || zVecDataFetch( data ) != vp ) return false;
    if( same_address ? vp != v[i] : vp == v[i] || !zVecEqual( vp, v[i], zTOL ) ) return false;
    i++;
  }
  return i == n && !zVecDataFetch( data );
}

void assert_vec_data_owned(zVec v[])
{
  zVecData data;
  zVec w, nn;
  int i;
  bool result;

  /* array */
  result = zVecDataInitArray( &data, 3, N ) && zVecDataIsEmpty( &data ) && zVecDataCapacity( &data ) == N;
  for( i=0; i<N; i++ ) result = result && zVecDataAdd( &data, v[i] );
  w = zVecAlloc( 2 );
  zEchoOff();
  result = result && !zVecDataAdd( &data, v[0] ); /* full */
  zEchoOn();
  result = result && check_order( &data, v, N, false );
  zVecDataDestroy( &data );
  result = result && zVecDataIsEmpty( &data ) && !zVecDataAdd( &data, v[0] );
  zVecDataInitArray( &data, 3, N );
  zEchoOff();
  result = result && !zVecDataAdd( &data, w ) && zVecDataSize( &data ) == 0; /* size mismatch */
  zEchoOn();
  zVecDataAdd( &data, v[1] );
  zVecDataAdd( &data, v[2] );
  result = result && zVecDataSize( &data ) == 2 && check_order( &data, v+1, 2, false );
  zVecDataDestroy( &data );
  zAssert( zVecDataInitArray, result );

  /* list */
  result = zVecDataInitList( &data ) && zVecDataIsEmpty( &data ) && zVecDataCapacity( &data ) == INT_MAX;
  for( i=0; i<N; i++ ) result = result && zVecDataAdd( &data, v[i] );
  result = result && check_order( &data, v, N, false );
  result = result && zIsTiny( zVecDataNN( &data, v[3], &nn ) ) && nn != v[3] && zVecEqual( nn, v[3], zTOL );
  zVecDataDestroy( &data );
  zAssert( zVecDataInitList, result );

  /* list of addresses */
  result = zVecDataInitAddrList( &data ) && zVecDataIsEmpty( &data );
  for( i=0; i<N; i++ ) result = result && zVecDataAdd( &data, v[i] );
  result = result && check_order( &data, v, N, true );
  result = result && zIsTiny( zVecDataNN( &data, v[2], &nn ) ) && nn == v[2];
  zVecDataDestroy( &data ); /* vectors are not freed */
  result = result && zVecDataIsEmpty( &data );
  zAssert( zVecDataInitAddrList, result );
  zVecFree( w );
}

void assert_vec_data_ref(zVec v[])
{
  zVecData data, view;
  zVecArray array;
  zVecList list;
  zVecAddrList addrlist;
  zVec nn;
  int i;
  bool result;

  zArrayAlloc( &array, zVec, N );
  for( i=0; i<N; i++ ) *zArrayElemNC(&array,i) = zVecClone( v[i] );
  result = zVecDataAssignArray( &data, &array ) && zVecDataCapacity( &data ) == N && !zVecDataAdd( &data, v[0] );
  for( i=0; i<N; i++ ) result = result && zVecDataFetch( &data ) == *zArrayElemNC(&array,i);
  result = result && !zVecDataFetch( &data ) && check_order( &data, v, N, false );
  zVecDataDestroy( &data ); /* nothing is freed */
  result = result && zVecDataIsEmpty( &data ) && zArraySize(&array) == N;
  zAssert( zVecDataAssignArray, result );
  zVecArrayFree( &array );

  zListInit( &list );
  zListInit( &addrlist );
  for( i=0; i<N; i++ ){
    zVecListInsertHead( &list, v[i] );
    zVecAddrListInsertHead( &addrlist, v[i] );
  }
  result = zVecDataAssignList( &data, &list ) && zVecDataCapacity( &data ) == INT_MAX && !zVecDataAdd( &data, v[0] ) &&
           check_order( &data, v, N, false );
  zVecDataDestroy( &data );
  zAssert( zVecDataAssignList, result );
  result = zListSize(&list) == N && zVecDataAssignAddrList( &data, &addrlist ) && check_order( &data, v, N, true ) &&
           zIsTiny( zVecDataNN( &data, v[4], &nn ) ) && nn == v[4] && !zVecDataAdd( &data, v[0] ) &&
           !zVecDataOwnsVectors( &data );
  zEchoOff();
  result = result && !zVecDataClear( &data );
  zEchoOn();
  result = result && zVecDataSelectRand( &data ) && zVecDataAssignData( &view, &data ) && check_order( &view, v, N, true );
  zVecDataDestroy( &view );
  zVecDataDestroy( &data );
  result = result && zListSize(&addrlist) == N;
  zAssert( zVecDataAssignAddrList, result );
  zVecListDestroy( &list );
  zVecAddrListDestroy( &addrlist );
}

void assert_vec_data_empty(zVec v[])
{
  zVecData data;
  zVec nn = v[0];
  bool result;

  zVecDataInit( &data );
  result = zVecDataIsEmpty( &data ) && zVecDataSize( &data ) == 0 && zVecDataCapacity( &data ) == 0 &&
           !zVecDataAdd( &data, v[0] ) && !zVecDataPeek( &data ) && !zVecDataFetch( &data ) &&
           zVecDataNN( &data, v[0], &nn ) == HUGE_VAL && !nn;
  zVecDataDestroy( &data );
  zEchoOff();
  result = result && !zVecDataAssignArray( &data, NULL ) && zVecDataIsEmpty( &data ) &&
                     !zVecDataAssignList( &data, NULL ) && zVecDataIsEmpty( &data );
  zEchoOn();
  zVecDataInitList( &data );
  zVecDataDestroy( &data );
  zVecDataDestroy( &data ); /* destroyed twice */
  result = result && zVecDataIsEmpty( &data );
  zAssert( zVecDataInit (empty set + null container + repeated destroy), result );
}

void assert_vec_data_clear(zVec v[])
{
  zVecData data, view, ref;
  zVecList list;
  zVec p;
  int i, n;
  bool result;

  zVecDataInitArray( &data, 3, N );
  for( i=0; i<N; i++ ) zVecDataAdd( &data, v[i] );
  result = zVecDataOwnsVectors( &data ) && zVecDataClear( &data ) && zVecDataIsEmpty( &data ) && zVecDataCapacity( &data ) == N;
  result = result && zVecDataAdd( &data, v[1] ) && check_order( &data, v+1, 1, false );
  zVecDataDestroy( &data );
  zVecDataInitList( &data );
  for( i=0; i<N; i++ ) zVecDataAdd( &data, v[i] );
  result = result && zVecDataOwnsVectors( &data ) && zVecDataClear( &data ) && zVecDataIsEmpty( &data ) && zVecDataAdd( &data, v[2] ) && check_order( &data, v+2, 1, false );
  zVecDataDestroy( &data );
  zVecDataInitAddrList( &data );
  zVecDataAdd( &data, v[0] );
  zListInit( &list );
  zVecDataAssignList( &ref, &list );
  zEchoOff();
  result = result && !zVecDataOwnsVectors( &ref ) && !zVecDataClear( &ref );
  zEchoOn();
  result = result && !zVecDataOwnsVectors( &data ) && zVecDataClear( &data ) && zVecDataIsEmpty( &data ) &&
           zVecDataAdd( &data, v[4] ) && check_order( &data, v+4, 1, true ); /* v[0] is not freed */
  zVecDataDestroy( &data );
  zAssert( zVecDataClear + zVecDataOwnsVectors, result );

  /* a view with an independent cursor */
  result = true;
  zVecDataInitList( &data );
  for( i=0; i<N; i++ ) zVecDataAdd( &data, v[i] );
  zVecDataRewind( &data );
  zVecDataFetch( &data );
  p = zVecDataPeek( &data ); /* the second vector */
  result = zVecDataAssignData( &view, &data ) && zVecDataSize( &view ) == N && !zVecDataAdd( &view, v[0] );
  for( n=0; zVecDataFetch( &view ); n++ );
  result = result && n == N && zVecDataPeek( &data ) == p; /* the cursor of data is kept */
  zVecDataDestroy( &view ); /* nothing is freed */
  result = result && check_order( &data, v, N, false );
  zVecDataDestroy( &data );
  zVecDataInitArray( &data, 3, N );
  zVecDataAdd( &data, v[3] );
  result = result && zVecDataAssignData( &view, &data ) && zVecDataSize( &view ) == 1 && check_order( &view, v+3, 1, false );
  zVecDataDestroy( &view );
  zVecDataDestroy( &data );
  zVecDataInit( &data );
  result = result && zVecDataAssignData( &view, &data ) && zVecDataIsEmpty( &view );
  zAssert( zVecDataAssignData, result );
}

void assert_vec_data_select_rand(zVec v[])
{
  zVecData data;
  zVec p;
  int i, j, k, count[N];
  bool result = true;

  for( k=0; k<2; k++ ){
    if( k == 0 ) zVecDataInitArray( &data, 3, N ); else zVecDataInitList( &data );
    for( i=0; i<N; i++ ) zVecDataAdd( &data, v[i] );
    for( i=0; i<N; i++ ) count[i] = 0;
    zVecDataRewind( &data );
    zVecDataFetch( &data );
    p = zVecDataPeek( &data );
    for( j=0; j<100*N; j++ ){
      zVecDataRewind( &data );
      if( !( p = zVecDataSelectRand( &data ) ) ){ result = false; break; }
      for( i=0; i<N; i++ ) if( zVecMatch( p, v[i] ) ){ count[i]++; break; }
      if( i == N ) result = false;
    }
    for( i=0; i<N; i++ ) if( count[i] == 0 ) result = false; /* every vector is selected */
    zVecDataRewind( &data );
    zVecDataFetch( &data );
    p = zVecDataPeek( &data );
    zVecDataSelectRand( &data );
    if( zVecDataPeek( &data ) != p ) result = false; /* the cursor is kept */
    zVecDataDestroy( &data );
  }
  zVecDataInitList( &data );
  zEchoOff();
  if( zVecDataSelectRand( &data ) ) result = false;
  zEchoOn();
  zVecDataDestroy( &data );
  zAssert( zVecDataSelectRand, result );
}

void assert_vec_data_tree(void)
{
  zVecData data, data2, empty;
  zVecTree tree, *node;
  zVec v, nn, w;
  int i, n = 200;
  bool result = true, result_nn = true;

  zVecDataInitList( &data );
  v = zVecAlloc( 3 );
  for( i=0; i<n; i++ ){
    zVecRandUniform( v, -1, 1 );
    zVecDataAdd( &data, v );
  }
  result = zVecDataToTree( &data, &tree ) == &tree;
  for( i=0; i<100; i++ ){
    zVecRandUniform( v, -1, 1 );
    if( !zIsTiny( zVecTreeNN( &tree, v, &node ) - zVecDataNN( &data, v, &nn ) ) || !zVecEqual( node->v, nn, zTOL ) ) result_nn = false;
  }
  zAssert( zVecDataToTree, result && result_nn );

  result = zVecDataInitAddrList( &data2 ) && zVecTreeToData( &tree, &data2 ) == &data2 && zVecDataSize( &data2 ) == n;
  for( i=0; i<100; i++ ){
    zVecRandUniform( v, -1, 1 );
    zVecTreeNN( &tree, v, &node );
    zVecDataNN( &data2, v, &nn );
    if( nn != node->v ) result = false; /* refers to vectors in the tree */
  }
  zVecDataDestroy( &data2 );
  zVecDataInitList( &data2 );
  result = result && zVecTreeToData( &tree, &data2 ) && zVecDataSize( &data2 ) == n;
  zVecDataRewind( &data );
  while( ( w = zVecDataFetch( &data ) ) ){
    zVecDataNN( &data2, w, &nn );
    if( !zVecEqual( nn, w, 0 ) ) result = false;
  }
  zVecDataDestroy( &data2 );
  zAssert( zVecTreeToData, result );

  result = zVecTreeAddData( &tree, &data ) == &tree && zVecTreeToData( &tree, zVecDataInitList( &data2 ) ) && zVecDataSize( &data2 ) == 2*n;
  zVecDataDestroy( &data2 );
  zVecTreeDestroy( &tree );
  zVecDataInit( &empty );
  zVecTreeInit( &tree, 3 );
  result = result && zVecTreeToData( &tree, zVecDataInitList( &data2 ) ) && zVecDataIsEmpty( &data2 ); /* empty tree */
  zVecDataDestroy( &data2 );
  zVecDataInitList( &data2 );
  zVecDataAdd( &data2, v );
  zVecFree( v );
  v = zVecAlloc( 2 );
  zVecDataAdd( &data2, v );
  zEchoOff();
  result = result && !zVecTreeAddData( &tree, &data2 ) && !zVecDataToTree( &empty, &tree ); /* size mismatch, empty set */
  zEchoOn();
  zVecTreeDestroy( &tree );
  zEchoOff();
  result = result && !zVecDataToTree( &data2, &tree ); /* size mismatch */
  zEchoOn();
  zVecTreeDestroy( &tree ); /* safe after failure */
  zAssert( zVecTreeAddData + zVecDataToTree (invalid cases), result );
  zVecDataDestroy( &data2 );
  zVecDataDestroy( &data );
  zVecFree( v );
}

int main(void)
{
  zVec v[N];
  int i;

  zRandInit();
  for( i=0; i<N; i++ ) v[i] = zVecCreateList( 3, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  assert_vec_data_owned( v );
  assert_vec_data_ref( v );
  assert_vec_data_empty( v );
  assert_vec_data_clear( v );
  assert_vec_data_select_rand( v );
  assert_vec_data_tree();
  for( i=0; i<N; i++ ) zVecFree( v[i] );
  return 0;
}
