#include <zm/zm.h>

void assert_mat_clone(void)
{
  const int rowsize = 12;
  const int colsize = 10;
  zMat src, dest;

  src = zMatAlloc( rowsize, colsize );
  zMatRandUniform( src, -10, 10 );
  dest = zMatClone( src );
  zAssert( zMatClone, zMatMatch( src, dest ) );
  zMatFree( src );
  zMatFree( dest );
}

void assert_mat_resize(void)
{
  zMat src, dest, part1, part2, part3;
  const int rowsize = 5;
  const int colsize = 8;
  const int regrowsize = 3;
  const int regcolsize = 3;
  const int n = 100;
  int i;
  bool result_failure, result1 = true, result2 = true, result3 = true;

  src  = zMatAlloc( rowsize, colsize );
  dest = zMatAlloc( rowsize, colsize );
  part1 = zMatAlloc( rowsize, regcolsize );
  part2 = zMatAlloc( regrowsize, colsize );
  part3 = zMatAlloc( regrowsize, regcolsize );
  /* failure cases */
  result_failure =
    !zMatRowResize( dest, rowsize + 1 ) &&
    !zMatColResize( dest, colsize + 1 ) &&
    !zMatResize( dest, rowsize + 1, colsize ) &&
    !zMatResize( dest, rowsize, colsize + 1 ) &&
    !zMatResize( dest, rowsize + 1, colsize + 1 );
  /* successful cases */
  for( i=0; i<n; i++ ){
    zMatRandUniform( src, -10, 10 );
    zMatResetSize( dest );
    zMatCopy( src, dest );
    zMatGet( src, 0, 0, part1 );
    zMatGet( src, 0, 0, part2 );
    zMatGet( src, 0, 0, part3 );
    zMatColResize( dest, regcolsize );
    if( !zMatEqual( dest, part1, zTOL ) ) result1 = false;
    zMatResetSize( dest );
    zMatRowResize( dest, regrowsize );
    if( !zMatEqual( dest, part2, zTOL ) ) result2 = false;
    zMatResetSize( dest );
    zMatResize( dest, regrowsize, regcolsize );
    if( !zMatEqual( dest, part3, zTOL ) ) result3 = false;
  }
  zMatFreeAtOnce( 5, src, dest, part1, part2, part3 );
  zAssert( zMatResetSize + zMatColResize + zMatRowResize + zMatResize (failure case), result_failure );
  zAssert( zMatResetSize + zMatColResize, result1 );
  zAssert( zMatResetSize + zMatRowResize, result2 );
  zAssert( zMatResetSize + zMatResize, result3 );
}

void assert_mat_ident(void)
{
  zMat m;
  const int largesize = 8;
  const int smallsize = 5;
  bool result1, result2, result3, result4, result5, result6;

  m = zMatAlloc( largesize, smallsize );
  zMatIdentNC( m );
  result1 = zMatIsIdent( m, zTOL );
  result4 = !zMatIdent( m );
  zMatFree( m );

  m = zMatAlloc( smallsize, largesize );
  zMatIdentNC( m );
  result2 = zMatIsIdent( m, zTOL );
  result5 = !zMatIdent( m );
  zMatFree( m );

  m = zMatAllocSqr( largesize );
  zMatIdentNC( m );
  result3 = zMatIsIdent( m, zTOL );
  result6 = zMatIdent( m ) && zMatIsIdent( m, zTOL );
  zMatFree( m );

  zAssert( zMatIdentNC + zMatIsIdent (rowsize > colsize), result1 );
  zAssert( zMatIdentNC + zMatIsIdent (rowsize < colsize), result2 );
  zAssert( zMatIdentNC + zMatIsIdent (rowsize = colsize), result3 );
  zAssert( zMatIdent + zMatIsIdent (rowsize > colsize), result4 );
  zAssert( zMatIdent + zMatIsIdent (rowsize < colsize), result5 );
  zAssert( zMatIdent + zMatIsIdent (rowsize = colsize), result6 );
}

void assert_mat_diag(void)
{
  zMat m;
  zVec diag;
  const int largesize = 8;
  const int smallsize = 5;
  int i;
  bool result1, result2, result3, result4, result5, result6;

  diag = zVecAlloc( largesize );
  for( i=0; i<zVecSizeNC(diag); i++ )
    zVecSetElemNC( diag, i, i*2+1 );

  m = zMatAlloc( largesize, smallsize );
  zMatDiagNC( m, diag );
  result1 = zMatIsDiag( m, zTOL );
  result4 = !zMatDiag( m, diag );
  zMatFree( m );

  m = zMatAlloc( smallsize, largesize );
  zMatDiagNC( m, diag );
  result2 = zMatIsDiag( m, zTOL );
  result5 = !zMatDiag( m, diag );
  zMatFree( m );

  m = zMatAllocSqr( largesize );
  zMatDiagNC( m, diag );
  result3 = zMatIsDiag( m, zTOL );
  result6 = zMatDiag( m, diag ) && zMatIsDiag( m, zTOL );
  zMatFree( m );

  zAssert( zMatDiagNC + zMatIsDiag (rowsize > colsize), result1 );
  zAssert( zMatDiagNC + zMatIsDiag (rowsize < colsize), result2 );
  zAssert( zMatDiagNC + zMatIsDiag (rowsize = colsize), result3 );
  zAssert( zMatDiag + zMatIsDiag (rowsize > colsize), result4 );
  zAssert( zMatDiag + zMatIsDiag (rowsize < colsize), result5 );
  zAssert( zMatDiag + zMatIsDiag (rowsize = colsize), result6 );
}

void assert_mat_is_symmetric(void)
{
  zMat m, mt;
  bool result = true;
  const int row_size = 12;

  m  = zMatAllocSqr( row_size );
  mt = zMatAllocSqr( row_size );
  zMatRandUniform( m, -10, 10 );
  zMatT( m, mt );
  zMatAddDRC( m, mt );
  result = zMatIsSymmetric( m ) && !zMatIsSymmetric( mt );
  zMatFree( m );
  zMatFree( mt );
  zAssert( zMatIsSymmetric, result );
}

void assert_mat_get_put(void)
{
  const int rowsize = 12;
  const int colsize = 10;
  zMat mat_test1, mat_test2, mat_test3;
  zVec vec_test1, vec_test2;
  int i, j;
  bool result;

  mat_test1 = zMatAlloc( rowsize, colsize );
  mat_test2 = zMatAlloc( rowsize, colsize );
  mat_test3 = zMatAlloc( 3, 2 );
  vec_test1 = zVecAlloc( colsize );
  vec_test2 = zVecAlloc( rowsize );
  zMatRandUniform( mat_test1, -10, 10 );
  zMatRandUniform( mat_test2, -10, 10 );
  zMatGet( mat_test1, 4, 3, mat_test3 );
  for( result=true, i=0; i<3; i++ )
    for( j=0; j<2; j++ )
      if( zMatElemNC(mat_test1,i+4,j+3) != zMatElemNC(mat_test3,i,j) ) result = false;
  zAssert( zMatGet, result );
  zMatPut( mat_test2, 5, 6, mat_test3 );
  for( result=true, i=0; i<3; i++ )
    for( j=0; j<2; j++ )
      if( zMatElemNC(mat_test2,i+5,j+6) != zMatElemNC(mat_test3,i,j) ) result = false;
  zAssert( zMatPut, result );
  zMatTGet( mat_test1, 4, 3, mat_test3 );
  for( result=true, i=0; i<3; i++ )
    for( j=0; j<2; j++ )
      if( zMatElemNC(mat_test1,4+j,i+3) != zMatElemNC(mat_test3,i,j) ) result = false;
  zAssert( zMatTGet, result );
  zMatTPut( mat_test2, 5, 6, mat_test3 );
  for( result=true, i=0; i<3; i++ )
    for( j=0; j<2; j++ )
      if( zMatElemNC(mat_test2,j+5,i+6) != zMatElemNC(mat_test3,i,j) ) result = false;
  zAssert( zMatTPut, result );

  zMatGetRow( mat_test1, 3, vec_test1 );
  zAssert( zMatGetRow, memcmp( zMatRowBufNC(mat_test1,3), zVecBufNC(vec_test1), sizeof(double)*colsize ) == 0 );
  zMatPutRow( mat_test2, 2, vec_test1 );
  zAssert( zMatPutRow, memcmp( zMatRowBufNC(mat_test2,2), zMatRowBufNC(mat_test1,3), sizeof(double)*colsize ) == 0 );
  zMatGetCol( mat_test1, 2, vec_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    if( zMatElemNC(mat_test1,i,2) != zVecElemNC(vec_test2,i) ) result = false;
  zAssert( zMatGetCol, result );
  zMatPutCol( mat_test2, 3, vec_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    if( zMatElemNC(mat_test2,i,3) != zMatElemNC(mat_test1,i,2) ) result = false;
  zAssert( zMatPutCol, result );
  zMatCopy( mat_test1, mat_test2 );
  zMatSwapRow( mat_test2, 3, 7 );
  zAssert( zMatSwapRow,
    memcmp( zMatRowBufNC(mat_test1,3), zMatRowBufNC(mat_test2,7), sizeof(double)*colsize ) == 0 &&
    memcmp( zMatRowBufNC(mat_test1,7), zMatRowBufNC(mat_test2,3), sizeof(double)*colsize ) == 0 );
  zMatCopy( mat_test1, mat_test2 );
  zMatSwapCol( mat_test2, 3, 7 );
  for( result=true, i=0; i<rowsize; i++ )
    if( zMatElemNC(mat_test1,i,3) != zMatElemNC(mat_test2,i,7) ||
        zMatElemNC(mat_test1,i,7) != zMatElemNC(mat_test2,i,3) ) result = false;
  zAssert( zMatSwapCol, result );
  zMatFreeAtOnce( 3, mat_test1, mat_test2, mat_test3 );
  zVecFreeAtOnce( 2, vec_test1, vec_test2 );
}

void assert_mat_elem_maxmin(void)
{
  double mat_array[] = {
    1, -2,  3, -4,
    9,-10, 11,-12,
   -5,  6, -7,  8,
  };
  zMatStruct mat;
  int ir, ic;
  double retval;

  zMatAssignArray( &mat, 3, 4, mat_array );
  retval = zMatElemMax( &mat, &ir, &ic );
  zAssert( zMatElemMax, retval == 11 && ir == 1 && ic == 2 );
  retval = zMatElemMin( &mat, &ir, &ic );
  zAssert( zMatElemMin, retval == -12 && ir == 1 && ic == 3 );
  retval = zMatElemAbsMax( &mat, &ir, &ic );
  zAssert( zMatElemAbsMax, retval == 12 && ir == 1 && ic == 3 );
  retval = zMatElemAbsMin( &mat, &ir, &ic );
  zAssert( zMatElemAbsMin, retval == 1 && ir == 0 && ic == 0 );
  zArray2Init( &mat );
}

void assert_mat_norm(void)
{
  double mat_array[] = {
    1, -2,  3, -4,
    9,-10, 11,-12,
   -5,  6, -7,  8,
  };
  zMatStruct mat;
  zMat m;
  int i, j;

  zMatAssignArray( &mat, 3, 4, mat_array );
  zAssert( zMatSqrNorm, zMatSqrNorm( &mat ) == 650 );
  zAssert( zMatInfNorm, zMatInfNorm( &mat ) == 42 );
  /* a matrix whose column size is smaller than its capacity, where the last row has the maximum sum
   * of absolute values so that a row misaligned with the capacity is detected. */
  m = zMatAlloc( 3, 6 );
  zMatSetColSize( m, 3 );
  for( i=0; i<3; i++ )
    for( j=0; j<3; j++ )
      zMatSetElemNC( m, i, j, zMatElemNC(&mat,(2*i)%3,j) );
  zAssert( zMatSqrNorm (more-capacity case), zMatSqrNorm( m ) == 426 );
  zAssert( zMatInfNorm (more-capacity case), zMatInfNorm( m ) == 30 );
  zMatFree( m );
  zArray2Init( &mat );
}

void assert_mat_arith(void)
{
  const int rowsize = 12;
  const int colsize = 10;
  zMat mat_test1, mat_test2, mat_test3;
  double k;
  int i, j;
  bool result;

  mat_test1 = zMatAlloc( rowsize, colsize );
  mat_test2 = zMatAlloc( rowsize, colsize );
  mat_test3 = zMatAlloc( rowsize, colsize );
  zMatRandUniform( mat_test1, -10, 10 );
  zMatRandUniform( mat_test2, -10, 10 );
  k = zRandF( -10, 10 );
  zMatAdd( mat_test1, mat_test2, mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)+zMatElemNC(mat_test2,i,j)-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatAdd, result );
  zMatSub( mat_test1, mat_test2, mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)-zMatElemNC(mat_test2,i,j)-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatSub, result );
  zMatRev( mat_test1, mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)+zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatRev, result );
  zMatMul( mat_test1, k, mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)*k-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatMul, result );
  zMatDiv( mat_test1, k, mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)/k-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatDiv, result );
  zMatCat( mat_test1, k, mat_test2, mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)+k*zMatElemNC(mat_test2,i,j)-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatCat, result );

  zMatCopy( mat_test1, mat_test3 );
  zMatAddDRC( mat_test3, mat_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)+zMatElemNC(mat_test2,i,j)-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatAddDRC, result );
  zMatCopy( mat_test1, mat_test3 );
  zMatSubDRC( mat_test3, mat_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)-zMatElemNC(mat_test2,i,j)-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatSubDRC, result );
  zMatCopy( mat_test1, mat_test3 );
  zMatRevDRC( mat_test3 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)+zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatRevDRC, result );
  zMatCopy( mat_test1, mat_test3 );
  zMatMulDRC( mat_test3, k );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)*k-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatMulDRC, result );
  zMatCopy( mat_test1, mat_test3 );
  zMatDivDRC( mat_test3, k );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)/k-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatDivDRC, result );
  zMatCopy( mat_test1, mat_test3 );
  zMatCatDRC( mat_test3, k, mat_test2 );
  for( result=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( !zIsTiny( zMatElemNC(mat_test1,i,j)+k*zMatElemNC(mat_test2,i,j)-zMatElemNC(mat_test3,i,j) ) ) result = false;
  zAssert( zMatCatDRC, result );
  zMatFreeAtOnce( 3, mat_test1, mat_test2, mat_test3 );
}

void assert_mat_transpose(void)
{
  const int rowsize = 12;
  const int colsize = 10;
  zMat mat_test1, mat_test2;
  double tr;
  int i, j;
  bool result_t, result_t_drc, result_trace;

  mat_test1 = zMatAlloc( rowsize, colsize );
  mat_test2 = zMatAlloc( colsize, rowsize );
  zMatRandUniform( mat_test1, -10, 10 );
  zMatT( mat_test1, mat_test2 );
  for( result_t=true, i=0; i<rowsize; i++ )
    for( j=0; j<colsize; j++ )
      if( zMatElemNC(mat_test1,i,j) != zMatElemNC(mat_test2,j,i) ) result_t = false;
  zMatTDRC( mat_test1 );
  result_t_drc = zMatMatch( mat_test1, mat_test2 );
  for( tr=0, i=0; i<zMin(rowsize,colsize); i++ )
    tr += zMatElem(mat_test2,i,i);
  result_trace = zIsTiny( tr - zMatTraceNC( mat_test2 ) );
  zMatFreeAtOnce( 2, mat_test1, mat_test2 );

  zAssert( zMatT, result_t );
  zAssert( zMatTDRC, result_t_drc );
  zAssert( zMatTraceNC, result_trace );
}

void assert_mul_mat_vec(void)
{
  zMat mat1, mat2, mat3, ans3, ans4, ans5, mat, mat_error;
  zVec vec1, vec2, ans1, ans2, vec, vec_error;
  double mat1_array[] = {
    2.0, 1.0,-1.0, 2.0,
    1.0, 3.0, 2.0,-1.0,
   -1.0, 2.0,-3.0, 1.0,
  };
  double mat2_array[] = {
    1.0, 1.0, 2.0,
    2.0,-2.0,-1.0,
   -1.0, 3.0, 2.0,
   -2.0, 1.0,-3.0,
  };
  double mat3_array[] = {
    1.0, 1.0, 2.0, 2.0,
   -2.0,-1.0,-1.0, 3.0,
    2.0,-2.0, 1.0,-3.0,
  };
  double vec1_array[] = {
    1.0, 3.0, 4.0,-2.0,
  };
  double vec2_array[] = {
    2.0,-1.0, 3.0,
  };
  double ans1_array[] = {
   -3.0, 20.0, -9.0,
  };
  double ans2_array[] = {
    0.0, 5.0,-13.0, 8.0,
  };
  double ans3_array[] = {
    1.0, -1.0, -5.0,
    7.0,  0.0,  6.0,
    4.0,-13.0,-13.0,
  };
  double ans4_array[] = {
    5.0,  2.0, -5.0,
    6.0,-10.0,  1.0,
   -3.0,  6.0,-12.0,
  };
  double ans5_array[] = {
    -2.0, 3.0, 2.0, 10.0,
    -1.0,-6.0, 1.0,  5.0,
   -11.0, 3.0,-7.0, 13.0,
     6.0, 1.0, 6.0, -2.0,
  };
  bool result_mv, result_mtv, result_mm, result_mmt, result_mtm;

  mat1 = zMatCloneArray( mat1_array, 3, 4 );
  mat2 = zMatCloneArray( mat2_array, 4, 3 );
  mat3 = zMatCloneArray( mat3_array, 3, 4 );
  vec1 = zVecCloneArray( vec1_array, 4 );
  vec2 = zVecCloneArray( vec2_array, 3 );
  ans1 = zVecCloneArray( ans1_array, 3 );
  ans2 = zVecCloneArray( ans2_array, 4 );
  ans3 = zMatCloneArray( ans3_array, 3, 3 );
  ans4 = zMatCloneArray( ans4_array, 3, 3 );
  ans5 = zMatCloneArray( ans5_array, 4, 4 );

  vec = zVecAlloc( 3 );
  vec_error = zVecAlloc( 3 );
  zMulMatVec( mat1, vec1, vec );
  zVecSub( vec, ans1, vec_error );
  result_mv = zVecIsTiny( vec_error );
  zVecFreeAtOnce( 2, vec, vec_error );

  vec = zVecAlloc( 4 );
  vec_error = zVecAlloc( 4 );
  zMulMatTVec( mat1, vec2, vec );
  zVecSub( vec, ans2, vec_error );
  result_mtv = zVecIsTiny( vec_error );
  zVecFreeAtOnce( 2, vec, vec_error );

  mat = zMatAllocSqr( 3 );
  mat_error = zMatAllocSqr( 3 );
  zMulMatMat( mat1, mat2, mat );
  zMatSub( mat, ans3, mat_error );
  result_mm = zMatIsTiny( mat_error );

  zMulMatMatT( mat1, mat3, mat );
  zMatSub( mat, ans4, mat_error );
  result_mmt = zMatIsTiny( mat_error );
  zMatFreeAtOnce( 2, mat, mat_error );

  mat = zMatAllocSqr( 4 );
  mat_error = zMatAllocSqr( 4 );
  zMulMatTMat( mat1, mat3, mat );
  zMatSub( mat, ans5, mat_error );
  result_mtm = zMatIsTiny( mat_error );
  zMatFreeAtOnce( 2, mat, mat_error );

  zMatFreeAtOnce( 6, mat1, mat2, mat3, ans3, ans4, ans5 );
  zVecFreeAtOnce( 4, vec1, vec2, ans1, ans2 );

  zAssert( zMulMatVec, result_mv );
  zAssert( zMulMatTVec, result_mtv );
  zAssert( zMulMatMat, result_mm );
  zAssert( zMulMatMatT, result_mmt );
  zAssert( zMulMatTMat, result_mtm );
}

void assert_vec_add_mul_mat_vec(void)
{
  zMat m;
  zVec v, v1, v2, v3, v4, v5;
  const int rowsize = 12;
  const int colsize = 10;
  const int testnum = 100;
  int i;
  bool result1, result2, result3, result4;

  m = zMatAlloc( rowsize, colsize );
  v = zVecAlloc( colsize );
  v1 = zVecAlloc( rowsize );
  v2 = zVecAlloc( rowsize );
  v3 = zVecAlloc( rowsize );
  v4 = zVecAlloc( rowsize );
  v5 = zVecAlloc( rowsize );
  result1 = result2 = result3 = result4 = true;
  for( i=0; i<testnum; i++ ){
    zMatRandUniform( m, -10, 10 );
    zVecRandUniform( v, -10, 10 );
    zVecRandUniform( v1,-10, 10 );
    zMulMatVec( m, v, v2 );
    zVecAdd( v1, v2, v3 );
    zVecAddMulMatVec( v1, m, v, v4 );
    zVecCopy( v1, v5 );
    zVecAddMulMatVecDRC( v5, m, v );
    if( !zVecEqual( v3, v4, zTOL ) ) result1 = false;
    if( !zVecEqual( v3, v5, zTOL ) ) result2 = false;
    zVecSub( v1, v2, v3 );
    zVecSubMulMatVec( v1, m, v, v4 );
    zVecCopy( v1, v5 );
    zVecSubMulMatVecDRC( v5, m, v );
    if( !zVecEqual( v3, v4, zTOL ) ) result3 = false;
    if( !zVecEqual( v3, v5, zTOL ) ) result4 = false;
  }
  zMatFree( m );
  zVecFreeAtOnce( 6, v, v1, v2, v3, v4, v5 );
  zAssert( zVecAddMulMatVec, result1 );
  zAssert( zVecAddMulMatVecDRC, result2 );
  zAssert( zVecSubMulMatVec, result3 );
  zAssert( zVecSubMulMatVecDRC, result4 );
}

void assert_mat_dyad(void)
{
  zVec vec_test1, vec_test2;
  zMat mat_test1, mat_test2, ans1, ans2, ans3, ans4, error;

  vec_test1 = zVecCreateList( 4, 1.0, 2.0, 3.0, 4.0 );
  vec_test2 = zVecCreateList( 3, 3.0, 2.0, 1.0 );
  mat_test1 = zMatCreateList( 4, 3,
    3.0, 1.0,-5.0,
    2.0,-4.0, 2.0,
    1.0,-3.0, 2.0,
   -2.0, 4.0,-1.0 );
  mat_test2 = zMatAlloc( 4, 3 );
  ans1 = zMatCreateList( 4, 3,
    3.0, 2.0, 1.0,
    6.0, 4.0, 2.0,
    9.0, 6.0, 3.0,
   12.0, 8.0, 4.0 );
  ans2 = zMatCreateList( 4, 3,
    6.0, 3.0,-4.0,
    8.0, 0.0, 4.0,
   10.0, 3.0, 5.0,
   10.0,12.0, 3.0 );
  ans3 = zMatCreateList( 4, 3,
    0.0,-1.0,-6.0,
   -4.0,-8.0, 0.0,
   -8.0,-9.0,-1.0,
  -14.0,-4.0,-5.0 );
  ans4 = zMatCreateList( 4, 3,
   -3.0, -3.0,-7.0,
  -10.0,-12.0,-2.0,
  -17.0,-15.0,-4.0,
  -26.0,-12.0,-9.0 );
  error = zMatAlloc( 4, 3 );

  zVecDyad( vec_test1, vec_test2, mat_test2 );
  zMatSub( mat_test2, ans1, error );
  zAssert( zVecDyad, zMatIsTiny( error ) );
  zMatCopy( mat_test1, mat_test2 );
  zMatAddDyad( mat_test2, vec_test1, vec_test2 );
  zMatSub( mat_test2, ans2, error );
  zAssert( zMatAddDyad, zMatIsTiny( error ) );
  zMatCopy( mat_test1, mat_test2 );
  zMatSubDyad( mat_test2, vec_test1, vec_test2 );
  zMatSub( mat_test2, ans3, error );
  zAssert( zMatSubDyad, zMatIsTiny( error ) );
  zMatCopy( mat_test1, mat_test2 );
  zMatCatDyad( mat_test2,-2, vec_test1, vec_test2 );
  zMatSub( mat_test2, ans4, error );
  zAssert( zMatCatDyad, zMatIsTiny( error ) );
  zVecFreeAtOnce( 2, vec_test1, vec_test2 );
  zMatFreeAtOnce( 7, mat_test1, mat_test2, ans1, ans2, ans3, ans4, error );
}

void assert_mat_quad(void)
{
  const int rowsize = 12;
  const int colsize = 10;
  zMat a, w1, w2, tmp1, tmp2, q1, q2, qt1, qt2, e1, e2;
  zVec wv1, wv2;

  a = zMatAlloc( rowsize, colsize );
  wv1 = zVecAlloc( colsize );
  wv2 = zVecAlloc( rowsize );
  w1 = zMatAllocSqr( colsize );
  w2 = zMatAllocSqr( rowsize );
  tmp1 = zMatAlloc( colsize, rowsize );
  tmp2 = zMatAlloc( rowsize, colsize );
  q1 = zMatAllocSqr( rowsize );
  q2 = zMatAllocSqr( colsize );
  qt1 = zMatAllocSqr( rowsize );
  qt2 = zMatAllocSqr( colsize );
  e1 = zMatAllocSqr( rowsize );
  e2 = zMatAllocSqr( colsize );

  zMatRandUniform( a, -10, 10 );
  zVecRandUniform( wv1, 0, 10 );
  zVecRandUniform( wv2, 0, 10 );
  zMatDiag( w1, wv1 );
  zMatDiag( w2, wv2 );

  zMatQuad( a, wv1, q1 );
  zMulMatMatT( w1, a, tmp1 );
  zMulMatMat( a, tmp1, qt1 );
  zMatSub( q1, qt1, e1 );
  zAssert( zMatQuad, zMatIsTiny( e1 ) );

  zMatTQuad( a, wv2, q2 );
  zMulMatMat( w2, a, tmp2 );
  zMulMatTMat( a, tmp2, qt2 );
  zMatSub( q2, qt2, e2 );
  zAssert( zMatTQuad, zMatIsTiny( e2 ) );

  zMatFreeAtOnce( 11, a, w1, w2, tmp1, tmp2, q1, q2, qt1, qt2, e1, e2 );
  zVecFreeAtOnce( 2, wv1, wv2 );
}

void assert_mulmatmatmatt(void)
{
  zMat a, q, m, qat, mtest;
  const int rowsize = 12;
  const int colsize = 10;

  a = zMatAlloc( rowsize, colsize );
  q = zMatAllocSqr( colsize );
  qat = zMatAlloc( colsize, rowsize );
  m = zMatAllocSqr( rowsize );
  mtest = zMatAllocSqr( rowsize );
  zMatRandUniform( a, -10, 10 );
  zMatRandUniform( q, -10, 10 );
  zMulMatMatMatTNC( a, q, m );
  zMulMatMatT( q, a, qat );
  zMulMatMat( a, qat, mtest );
  zAssert( zMulMatMatMatT, zMatEqual( m, mtest, zTOL ) );
  zMatFreeAtOnce( 5, a, q, m, qat, mtest );
}

void assert_mulmattmatmat(void)
{
  zMat a, q, m, qa, mtest;
  const int rowsize = 12;
  const int colsize = 10;

  a = zMatAlloc( rowsize, colsize );
  q = zMatAllocSqr( rowsize );
  qa = zMatAlloc( rowsize, colsize );
  m = zMatAllocSqr( colsize );
  mtest = zMatAllocSqr( colsize );
  zMatRandUniform( a, -10, 10 );
  zMatRandUniform( q, -10, 10 );
  zMulMatTMatMatNC( a, q, m );
  zMulMatMat( q, a, qa );
  zMulMatTMat( a, qa, mtest );
  zAssert( zMulMatMatMatT, zMatEqual( m, mtest, zTOL ) );
  zMatFreeAtOnce( 5, a, q, m, qa, mtest );
}

/* division by a tiny but nonzero value and by zero, including a matrix with a larger column capacity */
void assert_mat_div_tiny(void)
{
  zMat m1, m2;
  int i, j;
  bool result = true, result_zero;

  m1 = zMatAlloc( 5, 7 );
  m2 = zMatAlloc( 5, 7 );
  zMatRandUniform( m1, -1, 1 );
  if( !zMatDiv( m1, 1.0e-13, m2 ) ) result = false;
  for( i=0; i<zMatRowSizeNC(m1); i++ )
    for( j=0; j<zMatColSizeNC(m1); j++ )
      if( fabs( zMatElemNC(m2,i,j) - zMatElemNC(m1,i,j)/1.0e-13 ) > DBL_EPSILON * fabs( zMatElemNC(m1,i,j)/1.0e-13 ) ) result = false;
  result_zero = zMatDiv( m1, 0, m2 ) == NULL;
  zMatFree( m1 );
  zMatFree( m2 );
  zAssert( zMatDiv (tiny divisor), result );
  zAssert( zMatDiv (division by zero), result_zero );
}

int main(void)
{
  zRandInit();
  assert_mat_clone();
  assert_mat_div_tiny();
  assert_mat_resize();
  assert_mat_ident();
  assert_mat_diag();
  assert_mat_is_symmetric();
  assert_mat_get_put();
  assert_mat_elem_maxmin();
  assert_mat_norm();
  assert_mat_arith();
  assert_mat_transpose();
  assert_mul_mat_vec();
  assert_vec_add_mul_mat_vec();
  assert_mat_dyad();
  assert_mat_quad();
  assert_mulmatmatmatt();
  assert_mulmattmatmat();
  return EXIT_SUCCESS;
}
