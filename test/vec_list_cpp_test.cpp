#include <zm/zm_vec.h>

#define DIM 2
#define N   5

static bool check_list(zVecList *list, int n)
{
  zVecListCell *cp;
  int i = 0;

  if( zListSize(list) != n ) return false;
  zListForEach( list, cp ) /* inserted at the head in the order of 0, 1, ... */
    if( !zIsTiny( zVecElemNC(cp->data,0) - i++ ) ) return false;
  return i == n;
}

void assert_vec_list()
{
  zVec v, nn;
  bool result;

  v = zVecAlloc( DIM );
  {
    zVecList list;
    result = list.isEmpty();
    for(int i=0; i<N; i++ ){
      zVecSetElemList( v, (double)i, 0.0 );
      if( !list.insertHead( v ) ) result = false;
    }
    result = result && check_list( &list, N ) && list.head()->data != v;
    zVecSetElemList( v, 2.2, 0.0 );
    result = result && zIsTol( list.nearestNeighbor( v, &nn ) - 0.2, zTOL ) && zIsTiny( zVecElemNC(nn,0) - 2 );
    zVecSetElemList( v, -1.0, 0.0 );
    result = result && list.insertTail( v ) && zIsTiny( zVecElemNC(list.tail()->data,0) + 1 );
    zVecListCell *cp = list.deleteTail(); /* to be freed by the caller */
    zVecFree( cp->data );
    zFree( cp );
    result = result && check_list( &list, N );
    list.rdp( NULL, NULL, zTOL ); /* all points are on a line */
    result = result && zListSize( &list ) == 2;
    zVecList moved( std::move( list ) );
    result = result && list.isEmpty() && zListSize( &moved ) == 2;
    zVecList empty, moved_empty( std::move( empty ) );
    result = result && empty.isEmpty() && moved_empty.isEmpty() && moved_empty.insertHead( v ) && zListSize( &moved_empty ) == 1;
    moved.destroy();
    result = result && moved.isEmpty();
  } /* destroyed by the destructors */
  zAssert( C++::zVecList (insert + nearestNeighbor + rdp + move + destructor), result );

  {
    zVecList list;
    FILE *fp = tmpfile();
    fprintf( fp, "( 1 2 )\n( 3 4 )\n( 5 6 )\n" );
    rewind( fp );
    list.insertHead( v );
    result = list.fscan( fp ) && zListSize( &list ) == 3; /* the previous list is destroyed */
    fclose( fp );
  }
  zAssert( C++::zVecList (fscan), result );

  {
    zVecAddrList list;
    for(int i=0; i<N; i++ )
      if( !list.insertTail( v ) ) result = false;
    result = result && zListSize( &list ) == N && list.head()->data == v;
    zVecAddrList moved( std::move( list ) );
    result = result && list.isEmpty() && zListSize( &moved ) == N;
    moved.destroy(); /* v is not freed */
    result = result && moved.isEmpty() && zVecSizeNC(v) == DIM;
    moved.insertHead( v );
  } /* the cell is freed, but v is not */
  zAssert( C++::zVecAddrList (insert + move + destructor), result && zVecSizeNC(v) == DIM );
  zVecFree( v );
}

int main()
{
  assert_vec_list();
  return 0;
}
