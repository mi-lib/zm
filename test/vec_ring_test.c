#include <zm/zm_vec.h>

#define DIM 3
#define N   4

void assert_vec_ring(void)
{
  zVecRing ring;
  zVec v, c, s, e;
  int i;
  bool result;

  result = zVecRingAlloc( &ring, DIM, N ) && zRingSize(&ring) == N;
  for( i=0; i<N; i++ )
    if( zVecSizeNC(*zRingElem(&ring,i)) != DIM ) result = false;
  zAssert( zVecRingAlloc, result );

  v = zVecCreateList( DIM, 1.0, 2.0, 3.0 );
  result = zVecRingFill( &ring, v ) == v;
  for( i=0; i<N; i++ )
    if( !zVecMatch( *zRingElem(&ring,i), v ) ) result = false;
  e = zVecAlloc( DIM+1 );
  zEchoOff();
  result = result && !zVecRingFill( &ring, e );
  zEchoOn();
  zAssert( zVecRingFill, result );

  for( i=0; i<N; i++ ) zVecSetAll( *zRingElem(&ring,i), i+1 ); /* 1, 2, 3, 4 from the head */
  zRingIncHead( &ring ); /* 2, 3, 4, 1 from the head */
  c = zVecCreateList( 3, 1.0, 10.0, 100.0 );
  s = zVecAlloc( DIM );
  zVecSetAll( s, 1 );
  result = zVecRingCat( s, c, &ring ) == s && zIsTiny( zVecElemNC(s,0) - ( 1 + 2 + 30 + 400 ) );
  result = result && zVecRingLinearSum( s, c, &ring ) == s && zIsTiny( zVecElemNC(s,2) - ( 2 + 30 + 400 ) );
  zVecFree( c );
  c = zVecCreateList( N+1, 1.0, 1.0, 1.0, 1.0, 1000.0 ); /* the last coefficient is not used */
  result = result && zVecRingLinearSum( s, c, &ring ) == s && zIsTiny( zVecElemNC(s,1) - ( 2 + 3 + 4 + 1 ) );
  zEchoOff();
  result = result && !zVecRingCat( e, c, &ring ) && !zVecRingLinearSum( e, c, &ring ) &&
           zIsTiny( zVecElemNC(s,1) - ( 2 + 3 + 4 + 1 ) ); /* unchanged */
  zEchoOn();
  zAssert( zVecRingCat + zVecRingLinearSum, result );

  zVecRingFree( &ring );
  result = zRingSize(&ring) == 0 && !zRingBuf(&ring);
  zVecRingFree( &ring ); /* twice */
  result = result && zVecRingFill( &ring, v ) == v; /* nothing to fill */
  zAssert( zVecRingFree, result );
  zVecFreeAtOnce( 4, v, c, s, e );
}

int main(void)
{
  assert_vec_ring();
  return EXIT_SUCCESS;
}
