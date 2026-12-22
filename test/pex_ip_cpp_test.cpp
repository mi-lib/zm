#include <zm/zm_ip.h>

void assert_pexip()
{
  zVec t, x, v;
  bool result, result_term = false, result_dim = false;
  double term = 2.0;

  zPexIP p( term, 3 ), q, e;
  for(int i=0; i<=3; i++ ) p.setCoeff( i, i+1 ); /* 1 + 2s + 3s^2 + 4s^3, s = t/2 */
  result = p.dim() == 3 && p.coeff( 2 ) == 3 && zIsTiny( p.val( 1 ) - ( 1 + 1 + 0.75 + 0.5 ) ) &&
    zIsTiny( p.vel( 1 ) - ( 1 + 1.5 + 1.5 ) ) && zIsTiny( p.acc( 1 ) - ( 1.5 + 3 ) );
  zAssert( C++::zPexIP (constructor + val + vel + acc), result );
  v = zVecCreateList( 1, 0.5 );
  result = q.createBoundary( term, 0, 1, 2, 3, 4, 5, v ) && q.dim() == 6 &&
    zIsTiny( q.val( 0 ) ) && zIsTiny( q.vel( 0 ) - 1 ) && zIsTiny( q.acc( 0 ) - 2 ) &&
    zIsTiny( q.val( term ) - 3 ) && zIsTiny( q.vel( term ) - 4 ) && zIsTiny( q.acc( term ) - 5 ) && q.coeff( 3 ) == 0.5;
  result = result && q.createBoundary( term, 0, 0, 0, 1, 0, 0 ) && q.dim() == 5 && zIsTiny( q.val( term ) - 1 );
  zVecFree( v );
  zAssert( C++::zPexIP (createBoundary), result );
  t = zVecCreateList( 5, 0.0, 0.5, 1.0, 1.5, 2.0 );
  x = zVecAlloc( 5 );
  for(int i=0; i<5; i++ ) zVecSetElemNC( x, i, p.val( zVecElemNC(t,i) ) );
  result = q.createLSM( term, 3, t, x ) && q.dim() == 3;
  for(int i=0; i<=3; i++ ) if( !zIsTol( q.coeff( i ) - p.coeff( i ), 1.0e-10 ) ) result = false;
  result = result && q.createBoundaryLSM( term, p.val(0), p.vel(0), p.acc(0), p.val(term), p.vel(term), p.acc(term), 6, t, x ) && q.dim() == 6;
  for(int i=0; i<5; i++ ) if( !zIsTol( q.val( zVecElemNC(t,i) ) - zVecElemNC(x,i), 1.0e-10 ) ) result = false;
  zAssert( C++::zPexIP (createLSM + createBoundaryLSM), result );
  zPexIP r( std::move( q ) );
  result = !q.c && r.dim() == 6 && r.alloc( 1, 2 ) && r.dim() == 2 && r.term == 1;
  r._free();
  r._free();
  result = result && !r.c && !e.c;
  r.term = 2;
  r.init();
  result = result && !r.c && r.term == 1 && r.alloc( 3, 2 ) && r.dim() == 2;
  q.fprint( stdout ); /* prints nothing */
  zAssert( C++::zPexIP (move + alloc + free + init), result );
  try{ zPexIP f( 0, 3 ); } catch( std::invalid_argument & ){ result_term = true; }
  try{ zPexIP f( 1, -1 ); } catch( std::invalid_argument & ){ result_dim = true; }
  zAssert( C++::zPexIP (invalid), result_term && result_dim );
  zVecFree( t );
  zVecFree( x );
}

int main()
{
  assert_pexip();
  return 0;
}
