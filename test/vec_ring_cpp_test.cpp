#include <zm/zm_vec.h>

#define DIM 3
#define N   4

void assert_vec_ring()
{
  zVec v, c, s;
  bool result, result_dim = false, result_size = false;

  v = zVecCreateList( DIM, 1.0, 2.0, 3.0 );
  c = zVecCreateList( 2, 1.0, 10.0 );
  s = zVecAlloc( DIM );
  {
    zVecRing ring( DIM, N );
    result = ring.size == N && ring.fill( v ) == v && zVecMatch( ring.get( N-1 ), v );
    for(int i=0; i<N; i++ ) zVecSetAll( ring.get( i ), i+1 );
    ring.decHead(); /* 4, 1, 2, 3 from the head */
    result = result && ring.linearSum( s, c ) == s && zIsTiny( zVecElemNC(s,0) - 14 );
    ring.incHead();
    result = result && zVecElemNC(ring.get( 0 ),0) == 1;
    zVecRing moved( std::move( ring ) );
    result = result && ring.size == 0 && !ring.buf && !ring.get( 0 ) && moved.size == N && zVecElemNC(moved.get( 0 ),0) == 1;
    result = result && moved.alloc( 2, 3 ) && moved.size == 3 && zVecSizeNC(moved.get( 0 )) == 2;
    moved._free();
    result = result && moved.size == 0 && !moved.buf;
  } /* freed by the destructor */
  zAssert( C++::zVecRing (constructor + methods + move + destructor), result );
  try{ zVecRing r( 0, N ); } catch( std::invalid_argument & ){ result_dim = true; }
  try{ zVecRing r( DIM, 0 ); } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zVecRing (invalid), result_dim && result_size );
  zVecFreeAtOnce( 3, v, c, s );
}

int main()
{
  assert_vec_ring();
  return 0;
}
