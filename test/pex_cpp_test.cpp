#include <zm/zm_pex.h>

static bool pex_check(const zPexStruct &p, int dim, const double coeff[])
{
  if( p.dim() != dim ) return false;
  for(int i=0; i<=dim; i++ )
    if( !zIsTiny( p[i] - coeff[i] ) ) return false;
  return true;
}

void assert_operator()
{
  zPexStruct p1( 2 ), p2( 1 ), p, e;
  double c_add[] = { 2, 4, 3 }, c_sub[] = { 0, 0, 3 }, c_mul[] = { 1, 4, 7, 6 }, c_sum[] = { 3, 6, 3 };
  bool result, result_empty = false, result_dim = false;

  p1.setCoeffList( 1.0, 2.0, 3.0 );
  p2.setCoeffList( 1.0, 2.0 );
  zPexStruct q = p1 + p2;
  result = pex_check( q, 2, c_add ) && pex_check( p1 - p2, 2, c_sub ) && pex_check( p1 * p2, 3, c_mul ) && pex_check( p2 * p1, 3, c_mul );
  zAssert( C++::zPexStruct (binary operators), result );
  p = p2;               /* allocated and copied */
  result = p == p2 && p.dim() == 1;
  p = p1 * p2;          /* released and taken over */
  result = result && pex_check( p, 3, c_mul );
  p = p2;               /* released, allocated and copied */
  result = result && p == p2 && p != p1;
  p = q - p1 + p2 * p2 - p2 * p2; /* chain of temporary results */
  result = result && p == p2;
  zAssert( C++::zPexStruct (assignment + comparison), result );
  p += p1;              /* dimension of the left-hand side is less than that of the right-hand side */
  result = pex_check( p, 2, c_add );
  p += p2;
  result = result && pex_check( p, 2, c_sum );
  p -= p;               /* regulated to the zero polynomial */
  result = result && p.dim() == 0 && p[0] == 0;
  e -= p2;              /* empty left-hand side regarded as zero */
  result = result && e.dim() == 1 && e[0] == -1 && e[1] == -2;
  e._free();
  e += p1;
  result = result && e == p1;
  zAssert( C++::zPexStruct (compound assignment), result );
  e._free();
  try{ p = e + p1; } catch( std::invalid_argument & ){ result_empty = true; }
  try{ zPexStruct n( -1 ); } catch( std::invalid_argument & ){ result_dim = true; }
  zAssert( C++::zPexStruct (invalid), result_empty && result_dim );
}

/* check and free a newly allocated polynomial */
static bool pex_check_free(zPex p, int dim, const double coeff[])
{
  bool ret;

  ret = p && pex_check( *p, dim, coeff );
  zPexFree( p );
  return ret;
}

void assert_scalar()
{
  zPexStruct p( 2 ), q, e;
  double c_neg[] = { -1, -2, -3 }, c_mul[] = { 2, 4, 6 }, c_div[] = { 0.5, 1, 1.5 };
  bool result, result_zero = false, result_empty = false;

  p.setCoeffList( 1.0, 2.0, 3.0 );
  q = -p;
  result = pex_check( q, 2, c_neg ) && pex_check( p * 2, 2, c_mul ) && pex_check( 2 * p, 2, c_mul ) && pex_check( p / 2, 2, c_div );
  result = result && pex_check( -( p * 2 ) / 2 + p * 0, 2, c_neg );
  q = p * 0; /* regulated to the zero polynomial */
  result = result && q.dim() == 0 && q[0] == 0;
  q = p;
  q *= 2;
  result = result && pex_check( q, 2, c_mul );
  q /= 4;
  result = result && pex_check( q, 2, c_div );
  q *= 0;
  result = result && q.dim() == 0 && q[0] == 0;
  zAssert( C++::zPexStruct (scalar operators), result );
  try{ q = p / 0; } catch( zm::zero_division & ){ result_zero = true; }
  try{ q = -e; } catch( std::invalid_argument & ){ result_empty = true; }
  zAssert( C++::zPexStruct (scalar operators, invalid), result_zero && result_empty );
}

void assert_method()
{
  zPexStruct p( 3 ), f, q( 3 ), g( 3 );
  zPex pq, pr, pc;
  zVec factor;
  zComplex z{ 0.5, 1 }, c, cc;
  double array[] = { 1, -3, 3, -1 }, c_diff[] = { -3, 6, -3 }, c_intg[] = { 0, 1, -1.5, 1, -0.25 }, c_mod[] = { 0, 0, 0, -1 };
  bool result;
  FILE *fp;
  char buf[BUFSIZ];

  result = p.copyArray( 3, array ) && p.dim() == 3 && !p.copyArray( 2, array );
  pc = zm::pex::cloneArray( array, 2 );
  result = result && pc && zPexDim(pc) == 2 && zPexCoeff(pc,2) == 3;
  zPexFree( pc );
  pc = p.clone();
  result = result && zPexMatch( pc, &p ) && pc->copy( &q ) && q == p;
  zPexFree( pc );
  pc = zm::pex::alloc( 2 );
  result = result && pc && zPexDim(pc) == 2 && zPexCoeff(pc,0) == 0 && zPexCoeff(pc,2) == 0;
  zPexFree( pc );
  zAssert( C++::zPexStruct (copy + clone + zm::pex::cloneArray + zm::pex::alloc), result );
  factor = zVecCreateList( 3, 1.0, 1.0, 1.0 );
  pc = zm::pex::expand( factor ); /* (x-1)^3 */
  result = pc && *pc == -p;
  zPexFree( pc );
  zVecFree( factor );
  zCVec cfactor = zCVecAlloc( 2 );
  zComplexCreate( zCVecElemNC(cfactor,0), 1, 1 );
  zComplexCreate( zCVecElemNC(cfactor,1), 1,-1 );
  pc = zm::pex::expand( cfactor ); /* x^2 - 2x + 2 */
  double c_cexp[] = { 2, -2, 1 };
  result = result && pex_check_free( pc, 2, c_cexp );
  zCVecFree( cfactor );
  result = result && pex_check_free( p.diff(), 2, c_diff ) && pex_check_free( p.intg(), 4, c_intg );
  result = result && zIsTiny( p.val( 2 ) + 1 ) && zIsTiny( p.diffVal( 1, 2 ) + 3 ) && zIsTiny( p.diffVal( 3, 2 ) + 6 );
  c = p.val( z );
  zComplexSub( &z, zComplexCreate( &cc, 1, 0 ), &cc ); /* z - 1 */
  zComplexCMul( &cc, &cc, &z );
  zComplexCMul( &z, &cc, &z );
  result = result && zIsTiny( c.re + z.re ) && zIsTiny( c.im + z.im );
  result = result && p.modulo( -1, &g ) == &g && pex_check( g, 3, c_mod ); /* -(x-1)^3 */
  zAssert( C++::zPexStruct (zm::pex::expand + diff + intg + val + modulo), result );
  f = zPexStruct( 1 );
  f.setCoeffList( -1.0, 1.0 ); /* x - 1 */
  result = p.div( &f, &pq, &pr ) && pex_check( *pq * f + *pr, 3, array ) && zPexDim(pr) == 0 && zIsTiny( zPexCoeff(pr,0) );
  zPexFree( pq ); zPexFree( pr );
  f.setCoeffList( 1.0, 1.0 ); /* x + 1 */
  result = result && p.div( &f, &pq, &pr ) && *pq * f + *pr == p && zPexDim(pr) == 0 && zPexCoeff(pr,0) == p.val( -1 );
  zPexFree( pq ); zPexFree( pr );
  f = zPexStruct( 0 );
  result = result && !p.div( &f, &pq, &pr ) && !pq && !pr;
  zAssert( C++::zPexStruct (div), result );
  q = zPexStruct( 4 );
  q.copyArray( 4, c_intg );
  q[4] = 0;
  result = q.regulate()->dim() == 3 && p.regulate()->dim() == 3;
  zAssert( C++::zPexStruct (regulate), result );
  fp = tmpfile();
  p.fprint( fp );
  p.exprXFPrint( fp );
  p.exprFPrint( fp, 's' );
  rewind( fp );
  result = fgets( buf, BUFSIZ, fp ) && strcmp( buf, "3 ( 1 -3 3 -1 )\n" ) == 0 &&
           fgets( buf, BUFSIZ, fp ) && strcmp( buf, " - x^3 + 3 x^2 - 3 x + 1 \n" ) == 0 &&
           fgets( buf, BUFSIZ, fp ) && strcmp( buf, " - s^3 + 3 s^2 - 3 s + 1 \n" ) == 0;
  fclose( fp );
  zAssert( C++::zPexStruct (fprint + exprFPrint), result );
  pc = zm::pex::createList( 1, -3, 3.0, -1 );
  result = pc && zPexDim(pc) == 3 && *pc == p;
  zPexFree( pc );
  q = zPexStruct( 3 );
  result = result && q.setCoeffList( 1, -3, 3, -1 ) == &q && q == p;
  zEchoOff();
  result = result && !q.setCoeffList( 1, 2 ) && q == p;
  zEchoOn();
  q[0] += zTOL * 0.5;
  result = result && q != p && q.equal( p ) && !q.equal( p, zTOL * 0.1 );
  zAssert( C++::zPexStruct (setCoeffList + equal + zm::pex::createList), result );
  result = p.exprSPrint( buf, BUFSIZ, 'x' ) == buf && strcmp( buf, " - x^3 + 3 x^2 - 3 x + 1 " ) == 0;
  fp = tmpfile();
  p.fprint( fp );
  rewind( fp );
  pc = zm::pex::fscan( fp );
  fclose( fp );
  result = result && pc && *pc == p;
  zPexFree( pc );
  zAssert( C++::zPexStruct (exprSPrint + zm::pex::fscan), result );
}

int main()
{
  assert_operator();
  assert_scalar();
  assert_method();
  return 0;
}
