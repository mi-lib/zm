#include <zm/zm.h>

void assert_get_put(void)
{
  const int rowsize = 12;
  const int colsize = 10;
  zCMat mat_test1, mat_test2;
  zCVec vec_test1, vec_test2;
  int i;
  bool result;

  mat_test1 = zCMatAlloc( rowsize, colsize );
  mat_test2 = zCMatAlloc( rowsize, colsize );
  vec_test1 = zCVecAlloc( colsize );
  vec_test2 = zCVecAlloc( rowsize );
  zCMatRandUniform( mat_test1, -10, -5, 10, 5 );
  zCMatRandUniform( mat_test2, -10, -5, 10, 5 );

  zCMatGetRow( mat_test1, 3, vec_test1 );
  for( result=true, i=0; i<colsize; i++ )
    if( !zComplexMatch( zCMatElemNC(mat_test1,3,i), zCVecElemNC(vec_test1,i) ) ) result = false;
  zAssert( zCMatGetRow, result );
  zCMatPutRow( mat_test2, 2, vec_test1 );
  for( result=true, i=0; i<colsize; i++ )
    if( !zComplexMatch( zCMatElemNC(mat_test2,2,i), zCVecElemNC(vec_test1,i) ) ) result = false;
  zAssert( zCMatPutRow, result );
  zCMatGetCol( mat_test1, 2, vec_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    if( !zComplexMatch( zCMatElemNC(mat_test1,i,2), zCVecElemNC(vec_test2,i) ) ) result = false;
  zAssert( zCMatGetCol, result );
  zCMatPutCol( mat_test2, 3, vec_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    if( !zComplexMatch( zCMatElemNC(mat_test2,i,3), zCVecElemNC(vec_test2,i) ) ) result = false;
  zAssert( zCMatPutCol, result );
  zCMatCopy( mat_test1, mat_test2 );
  zCMatFree( mat_test1 );
  zCMatFree( mat_test2 );
  zCVecFree( vec_test1 );
  zCVecFree( vec_test2 );
}

void assert_cmul_cdiv_drc(void)
{
  zCMat m1, m2, m3;
  zComplex z;

  m1 = zCMatAlloc( 10, 20 );
  m2 = zCMatAlloc( 10, 20 );
  zCMatRandUniform( m1, -10, -10, 10, 10 );
  zComplexCreate( &z, zRandF(1,10), zRandF(-10,10) );
  m3 = zCMatClone( m1 );
  zCMatCMul( m1, &z, m2 );
  zCMatCMulDRC( m3, &z );
  zCMatSubDRC( m3, m2 );
  zAssert( zCMatCMulDRC, zCMatIsTol( m3, zTOL ) );
  zCMatCopy( m1, m3 );
  zCMatCDiv( m1, &z, m2 );
  zCMatCDivDRC( m3, &z );
  zCMatSubDRC( m3, m2 );
  zAssert( zCMatCDivDRC, zCMatIsTol( m3, zTOL ) );
  zCMatFree( m1 );
  zCMatFree( m2 );
  zCMatFree( m3 );
}

/* division by a complex number with a very small or large absolute value */
void assert_cdiv_scale(void)
{
  zCMat m1, m2;
  zComplex z, r;
  double scale[] = { 1.0e-7, 1.0e-200, 1.0e200 };
  int i, j, k;
  bool result = true, result_zero;

  m1 = zCMatAlloc( 10, 20 );
  m2 = zCMatAlloc( 10, 20 );
  zCMatRandUniform( m1, -10, -10, 10, 10 );
  for( k=0; k<sizeof(scale)/sizeof(double); k++ ){
    zComplexCreate( &z, zRandF(-10,10)*scale[k], zRandF(-10,10)*scale[k] );
    if( !zCMatCDiv( m1, &z, m2 ) ){
      result = false;
      continue;
    }
    for( i=0; i<zCMatRowSizeNC(m1); i++ )
      for( j=0; j<zCMatColSizeNC(m1); j++ ){ /* m2 z = m1 */
        zComplexCMul( zCMatElemNC(m2,i,j), &z, &r );
        zComplexSubDRC( &r, zCMatElemNC(m1,i,j) );
        if( zComplexAbs( &r ) > 10 * DBL_EPSILON * zComplexAbs( zCMatElemNC(m1,i,j) ) ) result = false;
      }
  }
  zComplexCreate( &z, 0, 0 );
  result_zero = zCMatCDiv( m1, &z, m2 ) == NULL;
  zCMatFree( m1 );
  zCMatFree( m2 );
  zAssert( zCMatCDiv (very small or large divisor), result );
  zAssert( zCMatCDiv (division by zero), result_zero );
}

/* division by a tiny real number */
void assert_div_tiny(void)
{
  zCMat m1, m2;
  int i, j;
  bool result = true, result_zero;

  m1 = zCMatAlloc( 10, 20 );
  m2 = zCMatAlloc( 10, 20 );
  zCMatRandUniform( m1, -1, -1, 1, 1 );
  if( !zCMatDiv( m1, 1.0e-13, m2 ) ) result = false;
  for( i=0; i<zCMatRowSizeNC(m1); i++ )
    for( j=0; j<zCMatColSizeNC(m1); j++ )
      if( fabs( zCMatElemNC(m2,i,j)->re - zCMatElemNC(m1,i,j)->re/1.0e-13 ) > DBL_EPSILON * fabs( zCMatElemNC(m1,i,j)->re/1.0e-13 ) ||
          fabs( zCMatElemNC(m2,i,j)->im - zCMatElemNC(m1,i,j)->im/1.0e-13 ) > DBL_EPSILON * fabs( zCMatElemNC(m1,i,j)->im/1.0e-13 ) )
        result = false;
  result_zero = zCMatDiv( m1, 0, m2 ) == NULL;
  zCMatFree( m1 );
  zCMatFree( m2 );
  zAssert( zCMatDiv (tiny divisor), result );
  zAssert( zCMatDiv (division by zero), result_zero );
}

void assert_cmat_match(void)
{
  zCMat m1, m2, m3;
  bool result;

  m1 = zCMatAlloc( 2, 3 );
  m3 = zCMatAlloc( 3, 2 );
  zCMatRandUniform( m1, -1, -1, 1, 1 );
  m2 = zCMatClone( m1 );
  result = zCMatMatch( m1, m2 ) && !zCMatMatch( m1, m3 ) && !zCMatEqual( m1, m3, zTOL );
  zCMatElemNC(m2,1,2)->re += 1.0e-14;
  result = result && !zCMatMatch( m1, m2 ) && zCMatEqual( m1, m2, zTOL ) && !zCMatEqual( m1, m2, 1.0e-16 );
  zCMatFree( m1 );
  zCMatFree( m2 );
  zCMatFree( m3 );
  zAssert( zCMatMatch + zCMatEqual, result );
}

void assert_cmul_mat_mat(void)
{
  zCMat m1, m2, m, mw;
  zCVec c, mc, col;
  int i, n = 100;
  bool result = true;

  m1 = zCMatAlloc( 3, 4 );
  m2 = zCMatAlloc( 4, 2 );
  m  = zCMatAlloc( 3, 2 );
  mw = zCMatAlloc( 2, 2 );
  c  = zCVecAlloc( 4 );
  mc = zCVecAlloc( 3 );
  col = zCVecAlloc( 3 );
  while( n-- > 0 ){
    zCMatRandUniform( m1, -10, -10, 10, 10 );
    zCMatRandUniform( m2, -10, -10, 10, 10 );
    zCMulMatMat( m1, m2, m );
    for( i=0; i<2; i++ ){
      zCMatGetCol( m2, i, c );
      zCMulMatVec( m1, c, mc );
      zCMatGetCol( m, i, col );
      if( !zCVecEqual( col, mc, zTOL ) ) result = false;
    }
  }
  result = result && !zCMulMatMat( m1, m1, m ) && !zCMulMatMat( m1, m2, mw );
  zCMatFree( m1 );
  zCMatFree( m2 );
  zCMatFree( m );
  zCMatFree( mw );
  zCVecFree( c );
  zCVecFree( mc );
  zCVecFree( col );
  zAssert( zCMulMatMat, result );
}

/* a complex matrix whose capacities are larger than the sizes, with sentinels out of the sizes. */
static zCMat cmat_wide(int row, int col)
{
  zCMat m;
  int i, j;

  m = zCMatAlloc( row+2, col+2 );
  for( i=0; i<row+2; i++ )
    for( j=0; j<col+2; j++ )
      zComplexCreate( zCMatElemNC(m,i,j), 999, -999 );
  zArray2Resize( m, row, col );
  return m;
}

/* check if a wide complex matrix keeps the sentinels and equals to a tight one. */
static bool cmat_wide_check(const zCMat wide, const zCMat tight)
{
  int i, j;

  for( i=0; i<zArray2RowCapacity(wide); i++ )
    for( j=0; j<zArray2ColCapacity(wide); j++ )
      if( i < zCMatRowSizeNC(wide) && j < zCMatColSizeNC(wide) ){
        if( !zComplexMatch( zCMatElemNC(wide,i,j), zCMatElemNC(tight,i,j) ) ) return false;
      } else
      if( zCMatElemNC(wide,i,j)->re != 999 || zCMatElemNC(wide,i,j)->im != -999 ) return false;
  return true;
}

void assert_cmat_capacity(void)
{
  zCMat w1, w2, w, w32, t1, t2, t, t32, wp, tp;
  zCVec v, wv, tv;
  zMat rm;
  zComplex z = { 1.5, -0.5 };
  bool result = true;

  w1 = cmat_wide( 2, 3 ); w2 = cmat_wide( 2, 3 ); w = cmat_wide( 2, 3 ); w32 = cmat_wide( 3, 2 ); wp = cmat_wide( 2, 2 );
  t1 = zCMatAlloc( 2, 3 ); t2 = zCMatAlloc( 2, 3 ); t = zCMatAlloc( 2, 3 ); t32 = zCMatAlloc( 3, 2 ); tp = zCMatAlloc( 2, 2 );
  v = zCVecAlloc( 3 ); wv = zCVecAlloc( 2 ); tv = zCVecAlloc( 2 );
  zCMatRandUniform( t1, -1, -1, 1, 1 );
  zCMatRandUniform( t2, -1, -1, 1, 1 );
  zCMatRandUniform( t32, -1, -1, 1, 1 );
  zCVecRandUniform( v, -1, -1, 1, 1 );
  zCMatCopy( t1, w1 ); zCMatCopy( t2, w2 ); zCMatCopy( t32, w32 );
  if( !cmat_wide_check( w1, t1 ) || !cmat_wide_check( w2, t2 ) || !cmat_wide_check( w32, t32 ) ) result = false;
  if( !zCMatMatch( w1, t1 ) || !zCMatEqual( w1, t1, 0 ) || zCMatMatch( w1, w2 ) ) result = false;
  zCMatAdd( w1, w2, w ); zCMatAdd( t1, t2, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatSub( w1, w2, w ); zCMatSub( t1, t2, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatRev( w1, w ); zCMatRev( t1, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatMul( w1, 3, w ); zCMatMul( t1, 3, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatDiv( w1, 3, w ); zCMatDiv( t1, 3, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatCMul( w1, &z, w ); zCMatCMul( t1, &z, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatCDiv( w1, &z, w ); zCMatCDiv( t1, &z, t ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatTouchup( w, 0.1 ); zCMatTouchup( t, 0.1 ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMatGetRow( w32, 2, wv ); zCMatGetRow( t32, 2, tv ); if( !zCVecMatch( wv, tv ) ) result = false;
  zCMatPutRow( w, 1, v ); zCMatPutRow( t, 1, v ); if( !cmat_wide_check( w, t ) ) result = false;
  zCMulMatVec( w1, v, wv ); zCMulMatVec( t1, v, tv ); if( !zCVecMatch( wv, tv ) ) result = false;
  zCMulMatMat( w1, w32, wp ); zCMulMatMat( t1, t32, tp ); if( !cmat_wide_check( wp, tp ) ) result = false;
  rm = zMatAlloc( 3, 4 );
  zMatRandUniform( rm, -1, 1 );
  zMatColResize( rm, 3 );
  zMatRowResize( rm, 2 );
  zMatToCMat( rm, w ); zMatToCMat( rm, t ); if( !cmat_wide_check( w, t ) ) result = false;
  if( zCMatElemNC(t,1,2)->re != zMatElemNC(rm,1,2) ) result = false;
  if( zCMatIsTol( w1, 0.5 ) || !zCMatIsTol( zCMatZero( w ), 0 ) || !cmat_wide_check( w, zCMatZero( t ) ) ) result = false;
  zMatFree( rm );
  zCMatFree( w1 ); zCMatFree( w2 ); zCMatFree( w ); zCMatFree( w32 ); zCMatFree( wp );
  zCMatFree( t1 ); zCMatFree( t2 ); zCMatFree( t ); zCMatFree( t32 ); zCMatFree( tp );
  zCVecFree( v ); zCVecFree( wv ); zCVecFree( tv );
  zAssert( zCMat (capacities larger than sizes), result );
}

int main(void)
{
  zRandInit();
  assert_get_put();
  assert_cmul_cdiv_drc();
  assert_cdiv_scale();
  assert_div_tiny();
  assert_cmat_match();
  assert_cmul_mat_mat();
  assert_cmat_capacity();
  return EXIT_SUCCESS;
}
