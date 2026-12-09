#include <zm/zm_le.h>

zMat generate_matrix_composition(zMat mat, int rank)
{
  zMat row_facto, col_facto;

  row_facto = zMatAlloc( zMatRowSize(mat), rank );
  col_facto = zMatAlloc( rank, zMatColSize(mat) );
  if( !row_facto || !col_facto ){
    ZALLOCERROR();
    mat = NULL;
    goto TERMINATE;
  }
  zMatRandUniform( row_facto, -10, 10 );
  zMatRandUniform( col_facto, -10, 10 );
  zMulMatMat( row_facto, col_facto, mat );
 TERMINATE:
  zMatFreeAtOnce( 2, row_facto, col_facto );
  return mat;
}

bool check_matrix_composition(zMat mat, zMat left_mat, zMat right_mat, double tol)
{
  zMat mat_check;
  bool result;

  if( !( mat_check = zMatAlloc( zMatRowSize(mat), zMatColSize(mat) ) ) ){
    ZALLOCERROR();
    return false;
  }
  zMulMatMat( left_mat, right_mat, mat_check );
  if( !( result = zMatEqual( mat, mat_check, tol ) ) ){
    eprintf( "matrix unrecovered.\n" );
    zMatSubDRC( mat_check, mat );
    zMatTouchup( mat_check, tol );
    eprintf( "LQ - A =" ); zMatFPrint( stderr, mat_check );
  }
  zMatFree( mat_check );
  return result;
}

bool check_matrix_orthogonality(zMat q, int rank, double tol)
{
  zMat qqt;
  bool result;

  qqt = zMatAllocSqr( rank );
  zMulMatMatT( q, q, qqt );
  if( !( result = zMatIsIdent( qqt, tol ) ) ){
    eprintf( "orthogonality unsatisfied.\n" );
    zMatTouchup( qqt, tol );
    eprintf( "Q Q^T =" ); zMatFPrint( stderr, qqt );
  }
  zMatFree( qqt );
  return result;
}

bool assert_mat_decomp_cholesky(int rowsize, int colsize, int n)
{
  int i;
  zMat m, mc, l, s;
  zIndex index;
  int count_success = 0;
  double tol;

  m = zMatAllocSqr( rowsize );
  mc = zMatAllocSqr( rowsize );
  l = zMatAllocSqr( rowsize );
  s = zMatAlloc( rowsize, colsize );
  index = zIndexAlloc( rowsize );
  for( i=0; i<n; i++ ){
    zMatResetSize( l );
    zMatRandUniform( s, -10, 10 );
    zMulMatMatT( s, s, m );
    tol = 1.0e-11 * zMax( zMatElemAbsMax( m, NULL, NULL ), 1.0 ); /* relative error */
    zMatDecompCholesky( m, l, index );
    zMulMatMatT( l, l, mc );
    zMatSubDRC( m, mc );
    if( zMatIsTol( m, tol ) ) count_success++;
  }
  eprintf( "success rate (%d x %d).(%d x %d) %d/%d ", rowsize, colsize, colsize, rowsize, count_success, n );
  zMatFreeAtOnce( 4, m, mc, l, s );
  zIndexFree( index );
  return count_success == n;
}

/* check Cholesky decomposition of a matrix with the expected rank (-1 for not positive semi-definite matrices). */
bool check_mat_decomp_cholesky(zMat m, int rank_expected, double tol)
{
  zMat l, llt = NULL;
  zIndex index;
  int rank;
  bool result = false;

  l = zMatAllocSqr( zMatRowSizeNC(m) );
  index = zIndexCreate( zMatRowSizeNC(m) );
  if( !l || !index ) goto TERMINATE;
  if( ( rank = zMatDecompCholesky( m, l, index ) ) != rank_expected ){
    eprintf( "assigned rank = %d / detected rank = %d\n", rank_expected, rank );
    goto TERMINATE;
  }
  if( rank <= 0 ){
    result = rank < 0 || zMatColSizeNC(l) == 0;
    goto TERMINATE;
  }
  if( !( llt = zMatAllocSqr( zMatRowSizeNC(m) ) ) ) goto TERMINATE;
  zMulMatMatT( l, l, llt );
  zMatSubDRC( llt, m );
  if( !( result = zMatIsTol( llt, tol ) ) )
    eprintf( "matrix unrecovered (maximum error = %g)\n", zMatElemAbsMax( llt, NULL, NULL ) );
 TERMINATE:
  zMatFreeAtOnce( 2, l, llt );
  zIndexFree( index );
  return result;
}

/* check if rank detection of Cholesky decomposition is independent of the scale of the matrix. */
bool assert_mat_decomp_cholesky_scale(int n)
{
  zMat s, m;
  const double scale[] = { 1.0e-14, 1.0, 1.0e6, 1.0e10 };
  const int nscale = sizeof(scale) / sizeof(double);
  int i, k;
  bool result = false;

  s = zMatAlloc( 6, 3 );
  m = zMatAllocSqr( 6 );
  if( !s || !m ) goto TERMINATE;
  result = true;
  for( k=0; k<nscale; k++ )
    for( i=0; i<n; i++ ){
      zMatRandUniform( s, -1, 1 );
      zMulMatMatT( s, s, m ); /* positive semi-definite matrix with the rank of 3 */
      zMatMulDRC( m, scale[k] );
      if( !check_mat_decomp_cholesky( m, 3, 1.0e-11 * zMatElemAbsMax( m, NULL, NULL ) ) ){ /* relative error */
        eprintf( "failed for scale = %g\n", scale[k] );
        result = false;
        break;
      }
    }
 TERMINATE:
  zMatFreeAtOnce( 2, s, m );
  return result;
}

/* indefinite and zero matrices in Cholesky decomposition. */
bool assert_mat_decomp_cholesky_degenerate(void)
{
  zMat m;
  const double scale[] = { 1.0e-14, 1.0, 1.0e10 };
  const int nscale = sizeof(scale) / sizeof(double);
  int k;
  bool result = true;

  for( k=0; k<nscale; k++ ){
    if( !( m = zMatCreateList( 3, 3, /* indefinite matrix */
      2.0, 1.0, 0.0,
      1.0, 2.0, 3.0,
      0.0, 3.0, 1.0 ) ) ) return false;
    zMatMulDRC( m, scale[k] );
    if( !check_mat_decomp_cholesky( m, -1, 0 ) ){
      eprintf( "indefinite matrix unrejected for scale = %g\n", scale[k] );
      result = false;
    }
    zMatFree( m );
  }
  if( !( m = zMatAllocSqr( 3 ) ) ) return false;
  zMatZero( m );
  if( !check_mat_decomp_cholesky( m, 0, 0 ) ){
    eprintf( "failed for zero matrix\n" );
    result = false;
  }
  zMatFree( m );
  return result;
}

bool assert_mat_decomp_lu(int rowsize, int colsize, int rank, int n)
{
  zMat mat, l, u;
  zIndex index;
  int i, count_success = 0;
  const double tol = 1.0e-11;

  mat = zMatAlloc( rowsize, colsize );
  l = zMatAlloc( rowsize, zMin( rowsize, colsize ) );
  u = zMatAlloc( zMin( rowsize, colsize ), colsize );
  index = zIndexAlloc( rowsize );
  for( i=0; i<n; i++ ){
    zMatResetSize( l );
    zMatResetSize( u );
    generate_matrix_composition( mat, rank );
    zMatDecompLU( mat, l, u, index );
    if( check_matrix_composition( mat, l, u, tol * zMax( zMatElemAbsMax( mat, NULL, NULL ), 1.0 ) ) ) /* relative error */
      count_success++;
  }
  eprintf( "success rate (%d x %d) rank=%d, %d/%d ", rowsize, colsize, rank, count_success, n );
  zMatFreeAtOnce( 3, mat, l, u );
  zIndexFree( index );
  return count_success == n;
}

/* check LU decomposition of a matrix with the expected rank. */
bool check_mat_decomp_lu(zMat m, int rank_expected, double tol)
{
  zMat l, u;
  zIndex index;
  int rank;
  bool result = false;

  l = zMatAlloc( zMatRowSizeNC(m), zMatMinSize(m) );
  u = zMatAlloc( zMatMinSize(m), zMatColSizeNC(m) );
  index = zIndexCreate( zMatRowSizeNC(m) );
  if( !l || !u || !index ) goto TERMINATE;
  if( ( rank = zMatDecompLU( m, l, u, index ) ) != rank_expected ){
    eprintf( "assigned rank = %d / detected rank = %d\n", rank_expected, rank );
    goto TERMINATE;
  }
  if( zMatColSizeNC(l) != rank || zMatRowSizeNC(u) != rank ){
    eprintf( "invalid sizes of factorized matrices (%d x %d), (%d x %d)\n", zMatRowSizeNC(l), zMatColSizeNC(l), zMatRowSizeNC(u), zMatColSizeNC(u) );
    goto TERMINATE;
  }
  result = rank == 0 ? true : check_matrix_composition( m, l, u, tol );
 TERMINATE:
  zMatFreeAtOnce( 2, l, u );
  zIndexFree( index );
  return result;
}

/* columns linearly dependent on the preceding ones in the middle of LU decomposition. */
bool assert_mat_decomp_lu_dependent_cols(void)
{
  zMat m[5];
  const int rank[] = { 2, 2, 2, 2, 0 };
  const int num = sizeof(rank) / sizeof(int);
  int i;
  bool result = false;
  const double tol = 1.0e-12;

  m[0] = zMatCreateList( 3, 3, /* the second column is skipped */
    1.0, 1.0, 1.0,
    1.0, 1.0, 2.0,
    1.0, 1.0, 3.0 );
  m[1] = zMatCreateList( 3, 4, /* the second and third columns are skipped */
    1.0, 1.0, 1.0, 1.0,
    2.0, 2.0, 2.0, 3.0,
    3.0, 3.0, 3.0, 5.0 );
  m[2] = zMatCreateList( 3, 6, /* the second to fifth columns are skipped (out of bounds of l in the old implementation) */
    3.0, 3.0, 3.0, 3.0, 3.0, 5.0,
    2.0, 2.0, 2.0, 2.0, 2.0, 5.0,
    1.0, 1.0, 1.0, 1.0, 1.0, 1.0 );
  m[3] = zMatCreateList( 4, 3, /* row-long case: the second column is skipped */
    1.0, 1.0, 1.0,
    1.0, 1.0, 2.0,
    1.0, 1.0, 3.0,
    1.0, 1.0, 4.0 );
  m[4] = zMatAlloc( 3, 4 ); /* zero matrix */
  for( i=0; i<num; i++ )
    if( !m[i] ) goto TERMINATE;
  zMatZero( m[4] );
  result = true;
  for( i=0; i<num; i++ )
    if( !check_mat_decomp_lu( m[i], rank[i], tol ) ){
      eprintf( "failed for case %d (%d x %d)\n", i, zMatRowSizeNC(m[i]), zMatColSizeNC(m[i]) );
      result = false;
    }
 TERMINATE:
  for( i=0; i<num; i++ ) zMatFree( m[i] );
  return result;
}

/* check if rank detection of LU decomposition is independent of the scale of the matrix. */
bool assert_mat_decomp_lu_scale(void)
{
  zMat m[2];
  const double scale[] = { 1.0e-13, 1.0, 1.0e8 };
  const int nscale = sizeof(scale) / sizeof(double);
  int i, k;
  bool result = true;

  for( k=0; k<nscale; k++ ){
    m[0] = zMatCreateList( 3, 4, /* column-long case: rank 2 (the second row is slightly independent) */
      1.0, 2.0, 3.0, 4.0,
      2.0, 4.0, 6.0, 8.000001,
      3.0, 6.0, 9.0, 12.0 );
    m[1] = zMatCreateList( 4, 3, /* row-long case: rank 2 (the second row is slightly independent) */
      1.0, 2.0, 3.0,
      2.0, 4.0, 6.000001,
      3.0, 6.0, 9.0,
      4.0, 8.0, 12.0 );
    if( !m[0] || !m[1] ){
      zMatFreeAtOnce( 2, m[0], m[1] );
      return false;
    }
    for( i=0; i<2; i++ ){
      zMatMulDRC( m[i], scale[k] );
      if( !check_mat_decomp_lu( m[i], 2, 1.0e-12 * zMax( scale[k], 1.0 ) ) ){
        eprintf( "failed for scale = %g (%d x %d)\n", scale[k], zMatRowSizeNC(m[i]), zMatColSizeNC(m[i]) );
        result = false;
      }
    }
    zMatFreeAtOnce( 2, m[0], m[1] );
  }
  return result;
}

/* check if l is a lower triangular matrix with rows permuted by index, namely, the index[k]-th row of l
 * has no nonzero component in the columns after the k-th (k < rank) or the rank-th (k >= rank). */
bool check_mat_decomp_lq_index(zMat l, zIndex index, int rank)
{
  int i, j, k;

  for( k=0; k<zIndexSizeNC(index); k++ ){
    i = zIndexElemNC(index,k);
    for( j=( k < rank ? k+1 : rank ); j<zMatColSizeNC(l); j++ )
      if( zMatElemNC(l,i,j) != 0 ){
        eprintf( "l is not lower triangular with rows permuted by the index: l(%d,%d) = %g\n", i, j, zMatElemNC(l,i,j) );
        return false;
      }
  }
  return true;
}

/* LQ decompositions with a check of the index vector. They return -2 if the check fails. */
int test_lq(zMat m, zMat l, zMat q)
{
  zIndex index;
  int rank;

  if( !( index = zIndexCreate( zMatRowSizeNC(m) ) ) ) return -1;
  if( ( rank = zMatDecompLQ( m, l, q, index ) ) >= 0 && !check_mat_decomp_lq_index( l, index, rank ) ) rank = -2;
  zIndexFree( index );
  return rank;
}

int test_lq_full(zMat m, zMat l, zMat q)
{
  zIndex index;
  int rank;

  if( !( index = zIndexCreate( zMatRowSizeNC(m) ) ) ) return -1;
  if( ( rank = zMatDecompLQFull( m, l, q, index ) ) >= 0 && !check_mat_decomp_lq_index( l, index, rank ) ) rank = -2;
  zIndexFree( index );
  return rank;
}

int test_lq_null(zMat m, zMat l, zMat q, zMat qnull)
{
  zIndex index;
  int rank;

  if( !( index = zIndexCreate( zMatRowSizeNC(m) ) ) ) return -1;
  if( ( rank = zMatDecompLQNull( m, l, q, qnull, index ) ) >= 0 && !check_mat_decomp_lq_index( l, index, rank ) ) rank = -2;
  zIndexFree( index );
  return rank;
}

bool assert_mat_decomp_lq_one(int rowsize, int colsize, int rank_max, int n)
{
  zMat mat, l, q;
  int i, size, rank, rank_result, count_success = 0;
  const double tol = 1.0e-9;

  mat = zMatAlloc( rowsize, colsize );
  size = zMatMinSize( mat );
  l = zMatAlloc( rowsize, size );
  q = zMatAlloc( size, colsize );
  if( !mat || !l || !q ) goto TERMINATE;
  for( i=0; i<n; i++ ){
    zMatResetSize( l );
    zMatResetSize( q );
    rank = zRandI( 1, rank_max );
    generate_matrix_composition( mat, rank );
    rank_result = test_lq( mat, l, q );
    if( rank_result != rank )
      eprintf( "assigned rank = %d / detected rank = %d, forcibly truncate.\n", rank, rank_result );
    if( check_matrix_composition( mat, l, q, tol ) && check_matrix_orthogonality( q, rank, tol ) ) count_success++;
  }
 TERMINATE:
  eprintf( "success rate (%d x %d), %d/%d ", zMatRowSize(mat), zMatColSize(mat), count_success, n );
  zMatFreeAtOnce( 3, mat, l, q );
  return count_success == n;
}

/* zero matrix case. */
bool assert_mat_decomp_lq_zero(int rowsize, int colsize)
{
  zMat m, l, q;
  int size;
  bool result = false;

  size = zMin( rowsize, colsize );
  m = zMatAlloc( rowsize, colsize );
  l = zMatAlloc( rowsize, size );
  q = zMatAlloc( size, colsize );
  if( m && l && q ){
    zMatZero( m );
    if( test_lq( m, l, q ) == 0 &&
        zMatRowSizeNC(l) == rowsize && zMatColSizeNC(l) == 0 &&
        zMatRowSizeNC(q) == 0 && zMatColSizeNC(q) == colsize ) result = true;
  }
  zMatFreeAtOnce( 3, m, l, q );
  return result;
}

/* skipped-row compaction in the Q-workspace. */
bool assert_mat_decomp_lq_dependent_rows(void)
{
  zMat m[2], l, q;
  int i, rank;
  bool result = false;
  const double tol = 1.0e-10;

  m[0] = zMatCreateList( 3, 3, /* square case to skip the second row. */
    1.0, 0.0, 0.0,
    2.0, 0.0, 0.0,
    0.0, 1.0, 0.0 );
  m[1] = zMatCreateList( 3, 4, /* column-long case to skip the second row. */
    1.0, 0.0, 0.0, 0.0,
    2.0, 0.0, 0.0, 0.0,
    0.0, 1.0, 0.0, 0.0 );
  l = zMatAllocSqr( 3 );
  q = zMatAlloc( 3, 4 );
  if( !m[0] || !m[1] || !l || !q ) goto TERMINATE;
  result = true;
  for( i=0; i<2; i++ ){
    zMatSetSize( l, zMatRowSizeNC( m[i] ), zMatRowSizeNC( m[i] ) );
    zMatSetSize( q, zMatRowSizeNC( m[i] ), zMatColSizeNC( m[i] ) );
    rank = test_lq( m[i], l, q );
    if( rank != 2 ||
        !check_matrix_composition( m[i], l, q, tol ) ||
        !check_matrix_orthogonality( q, rank, tol ) ) result = false;
  }
 TERMINATE:
  zMatFreeAtOnce( 4, m[0], m[1], l, q );
  return result;
}

/* check if tiny errors are rejected in row/column compactions. */
bool assert_mat_decomp_lq_rank(void)
{
  zMat m[3], l, q;
  int i, size, rank;
  bool result = false;
  const double residual = 1.0e-13;

  m[0] = zMatCreateList( 3, 3, /* square case */
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 1.0, residual );
  m[1] = zMatCreateList( 3, 4, /* column-long case */
    1.0, 0.0, 0.0, 0.0,
    0.0, 1.0, 0.0, 0.0,
    0.0, 1.0, residual, 0.0 );
  m[2] = zMatCreateList( 4, 3, /* row-long case */
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 1.0, residual,
    0.0, 1.0, 0.0 );
  l = zMatAlloc( 4, 3 );
  q = zMatAlloc( 3, 4 );
  if( !m[0] || !m[1] || !m[2] || !l || !q ) goto TERMINATE;
  result = true;
  for( i=0; i<3; i++ ){
    size = zMatMinSize( m[i] );
    zMatSetSize( l, zMatRowSizeNC( m[i] ), size );
    zMatSetSize( q, size, zMatColSizeNC( m[i] ) );
    rank = test_lq( m[i], l, q );
    if( rank != 2 || zMatColSizeNC(l) != rank || zMatRowSizeNC(q) != rank ) result = false;
  }
 TERMINATE:
  zMatFreeAtOnce( 5, m[0], m[1], m[2], l, q );
  return result;
}

/* check LQ decomposition of a matrix with the expected rank (negative value to skip rank check). */
bool check_mat_decomp_lq(zMat m, int rank_expected, double tol_comp, double tol_orth)
{
  zMat l, q;
  int size, rank;
  bool result = false;

  size = zMatMinSize( m );
  l = zMatAlloc( zMatRowSizeNC(m), size );
  q = zMatAlloc( size, zMatColSizeNC(m) );
  if( !l || !q ) goto TERMINATE;
  if( ( rank = test_lq( m, l, q ) ) <= 0 ) goto TERMINATE;
  if( rank_expected >= 0 && rank != rank_expected ){
    eprintf( "assigned rank = %d / detected rank = %d\n", rank_expected, rank );
    goto TERMINATE;
  }
  result = check_matrix_composition( m, l, q, tol_comp ) && check_matrix_orthogonality( q, rank, tol_orth );
 TERMINATE:
  zMatFreeAtOnce( 2, l, q );
  return result;
}

/* check if rank detection is independent of the scale of the matrix. */
bool assert_mat_decomp_lq_scale(void)
{
  zMat m[2];
  const double scale[] = { 1.0e-12, 1.0, 1.0e8 };
  const int nscale = sizeof(scale) / sizeof(double);
  int i, k;
  bool result = false;

  for( k=0; k<nscale; k++ ){
    m[0] = zMatCreateList( 3, 4, /* column-long case: rank 2 (the second row is slightly independent) */
      1.0, 2.0, 3.0, 4.0,
      2.0, 4.0, 6.0, 8.000001,
      3.0, 6.0, 9.0, 12.0 );
    m[1] = zMatCreateList( 4, 3, /* row-long case: rank 2 (the second row is slightly independent) */
      1.0, 2.0, 3.0,
      2.0, 4.0, 6.000001,
      3.0, 6.0, 9.0,
      4.0, 8.0, 12.0 );
    if( !m[0] || !m[1] ) goto TERMINATE;
    for( i=0; i<2; i++ ){
      zMatMulDRC( m[i], scale[k] );
      if( !check_mat_decomp_lq( m[i], 2, 1.0e-12 * scale[k], 1.0e-7 ) ){
        eprintf( "failed for scale = %g (%d x %d)\n", scale[k], zMatRowSizeNC(m[i]), zMatColSizeNC(m[i]) );
        goto TERMINATE;
      }
    }
    zMatFreeAtOnce( 2, m[0], m[1] );
  }
  return true;
 TERMINATE:
  zMatFreeAtOnce( 2, m[0], m[1] );
  return result;
}

/* check accuracy of LQ decomposition of ill-conditioned (Hilbert) matrices. */
bool assert_mat_decomp_lq_illcond(void)
{
  zMat m, mt;
  int n, i, j;
  bool result = true;
  const double tol_comp = 1.0e-12, tol_orth = 1.0e-6;

  for( n=6; n<=8; n+=2 ){
    m = zMatAlloc( n+2, n );
    mt = zMatAlloc( n, n+2 );
    if( !m || !mt ){
      zMatFreeAtOnce( 2, m, mt );
      return false;
    }
    for( i=0; i<n+2; i++ )
      for( j=0; j<n; j++ )
        zMatSetElemNC( m, i, j, 1.0/(i+j+1) );
    zMatTNC( m, mt );
    if( !check_mat_decomp_lq( m, n, tol_comp, tol_orth ) ){ /* row-long case */
      eprintf( "failed for %d x %d Hilbert matrix\n", n+2, n );
      result = false;
    }
    if( !check_mat_decomp_lq( mt, n, tol_comp, tol_orth ) ){ /* column-long case */
      eprintf( "failed for %d x %d Hilbert matrix\n", n, n+2 );
      result = false;
    }
    zMatFreeAtOnce( 2, m, mt );
  }
  return result;
}

/* a random matrix with orthonormal columns by Gram=Schmidt's method with reorthogonalization. */
void mat_rand_orthonormal_col(zMat u)
{
  int i, j, k, n;
  double s;

  zMatRandUniform( u, -1, 1 );
  for( j=0; j<zMatColSizeNC(u); j++ ){
    for( n=0; n<2; n++ )
      for( k=0; k<j; k++ ){
        for( s=0, i=0; i<zMatRowSizeNC(u); i++ ) s += zMatElemNC(u,i,k) * zMatElemNC(u,i,j);
        for( i=0; i<zMatRowSizeNC(u); i++ ) zMatElemNC(u,i,j) -= s * zMatElemNC(u,i,k);
      }
    for( s=0, i=0; i<zMatRowSizeNC(u); i++ ) s += zSqr( zMatElemNC(u,i,j) );
    for( s=sqrt(s), i=0; i<zMatRowSizeNC(u); i++ ) zMatElemNC(u,i,j) /= s;
  }
}

/* check zMatDecompLQReorth() for column-long matrices with prescribed singular values and ranks, where
 * the orthogonality of Q by zMatDecompLQ() is lost in proportion to the condition number. The rank has
 * to be the same with that by zMatDecompLQ(), and the orthogonality has to be within the order of the
 * machine epsilon. */
bool assert_mat_decomp_lq_reorth(int n)
{
  zMat u, v, m, l, q, lq;
  zIndex index;
  double sv[20], kappa;
  long double acc;
  int r, c, k, i, j, p, rank[2], trial;
  bool result = true;
  const double tol_comp = 1.0e-14, tol_orth = 1.0e-14;

  for( trial=0; trial<n; trial++ ){
    r = zRandI( 2, 20 );
    c = zRandI( r, 30 );
    k = zRandI( 1, r );
    kappa = pow( 10, zRandF( 0, 10 ) );
    for( p=0; p<k; p++ ) sv[p] = k == 1 ? 1 : pow( kappa, -(double)p/(k-1) );
    u = zMatAlloc( r, k );
    v = zMatAlloc( c, k );
    m = zMatAlloc( r, c );
    l = zMatAllocSqr( r );
    q = zMatAlloc( r, c );
    lq = zMatAlloc( r, c );
    index = zIndexCreate( r );
    mat_rand_orthonormal_col( u );
    mat_rand_orthonormal_col( v );
    for( i=0; i<r; i++ ) /* m = U S V^T */
      for( j=0; j<c; j++ ){
        for( acc=0, p=0; p<k; p++ ) acc += (long double)zMatElemNC(u,i,p) * sv[p] * zMatElemNC(v,j,p);
        zMatSetElemNC( m, i, j, acc );
      }
    rank[0] = zMatDecompLQ( m, l, q, index );
    zMatSetSizeNC( l, r, r );
    zMatSetSizeNC( q, r, c );
    rank[1] = zMatDecompLQReorth( m, l, q, index );
    if( rank[0] != k || rank[1] != k ){
      eprintf( "rank = %d (zMatDecompLQ), %d (zMatDecompLQReorth), expected %d\n", rank[0], rank[1], k );
      result = false;
    } else
    if( !check_mat_decomp_lq_index( l, index, rank[1] ) ){
      result = false;
    } else{
      zMulMatMat( l, q, lq );
      zMatSubDRC( lq, m );
      if( !( zMatNorm( lq ) <= tol_comp * zMatNorm( m ) ) ){
        eprintf( "relative error of the composition = %g\n", zMatNorm( lq ) / zMatNorm( m ) );
        result = false;
      }
      if( !check_matrix_orthogonality( q, rank[1], tol_orth ) ) result = false;
    }
    zMatFreeAtOnce( 6, u, v, m, l, q, lq );
    zIndexFree( index );
  }
  return result;
}

bool assert_mat_decomp_lq_full_one(int rowsize, int colsize, int rank_max, int n)
{
  zMat mat, l, q;
  int i, rank, rank_result, count_success = 0;
  const double tol = 1.0e-10;

  mat = zMatAlloc( rowsize, colsize );
  l = zMatAlloc( zMatRowSize(mat), zMatColSize(mat) );
  q = zMatAllocSqr( zMatColSize(mat) );
  if( !mat || !l || !q ) goto TERMINATE;
  for( i=0; i<n; i++ ){
    zMatResetSize( l );
    zMatResetSize( q );
    rank = zRandI( 1, rank_max );
    generate_matrix_composition( mat, rank );
    rank_result = test_lq_full( mat, l, q );
    if( rank_result != rank ){
      eprintf( "assigned rank = %d / detected rank = %d, forcibly truncate.\n", rank, rank_result );
    }
    zMatColResize( l, rank );
    zMatRowResize( q, rank );
    if( check_matrix_composition( mat, l, q, tol * zMax( zMatElemAbsMax( mat, NULL, NULL ), 1.0 ) ) && /* relative error */
        check_matrix_orthogonality( q, rank, tol ) ) count_success++;
  }
 TERMINATE:
  eprintf( "number of success (%d x %d), %d/%d ", zMatRowSize(mat), zMatColSize(mat), count_success, n );
  zMatFreeAtOnce( 3, mat, l, q );
  return count_success == n;
}

bool assert_mat_decomp_lq_nullspace(int rowsize, int colsize, int rank, int n)
{
  zMat mat, l, q, qnull, zero_check;
  int i, rank_result, count_success = 0;
  const double tol = 1.0e-10;

  mat = zMatAlloc( rowsize, colsize );
  l = zMatAlloc( zMatRowSize(mat), zMatColSize(mat) );
  q = zMatAllocSqr( zMatColSize(mat) );
  qnull = zMatAllocSqr( zMatColSize(mat) );
  if( !mat || !l || !q || !qnull ) goto TERMINATE;
  for( i=0; i<n; i++ ){
    zMatResetSize( l );
    zMatResetSize( q );
    generate_matrix_composition( mat, rank );
    rank_result = test_lq_null( mat, l, q, qnull );
    if( zMatColSizeNC(mat) == rank_result ){
      count_success++;
    } else{
      zero_check = zMatAlloc( rowsize, zMatColSizeNC(mat) - rank_result );
      zMulMatMat( mat, qnull, zero_check );
      if( zMatIsTol( zero_check, tol * zMax( zMatElemAbsMax( mat, NULL, NULL ), 1.0 ) ) ){ /* relative error */
        count_success++;
      } else{
        eprintf( "%g ", zMatElemAbsMax( zero_check, NULL, NULL ) );
      }
      zMatFree( zero_check );
    }
  }
 TERMINATE:
  eprintf( "number of success (%d x %d) rank=%d) %d/%d ", zMatRowSize(mat), zMatColSize(mat), rank, count_success, n );
  zMatFreeAtOnce( 4, mat, l, q, qnull );
  return count_success == n;
}

/* check full-sized LQ decomposition and the null space of a matrix with the expected rank. */
bool check_mat_decomp_lq_full(zMat m, int rank_expected, double tol)
{
  zMat l, q, qnull, zero_check = NULL;
  int rank;
  bool result = false;

  l = zMatAlloc( zMatRowSizeNC(m), zMatColSizeNC(m) );
  q = zMatAllocSqr( zMatColSizeNC(m) );
  qnull = zMatAllocSqr( zMatColSizeNC(m) );
  if( !l || !q || !qnull ) goto TERMINATE;
  if( ( rank = test_lq_full( m, l, q ) ) != rank_expected ){
    eprintf( "assigned rank = %d / detected rank = %d\n", rank_expected, rank );
    goto TERMINATE;
  }
  if( !check_matrix_composition( m, l, q, tol ) ||
      !check_matrix_orthogonality( q, zMatColSizeNC(m), tol ) ) goto TERMINATE;
  zMatResetSize( l );
  zMatResetSize( q );
  if( ( rank = test_lq_null( m, l, q, qnull ) ) != rank_expected ||
      zMatRowSizeNC(qnull) != zMatColSizeNC(m) || zMatColSizeNC(qnull) != zMatColSizeNC(m) - rank ){
    eprintf( "invalid size of null space (%d x %d) for rank %d\n", zMatRowSizeNC(qnull), zMatColSizeNC(qnull), rank );
    goto TERMINATE;
  }
  if( rank == 0 ){ /* zero matrix */
    result = zMatIsIdent( qnull, tol );
    goto TERMINATE;
  }
  if( zMatColSizeNC(qnull) > 0 ){
    if( !( zero_check = zMatAlloc( zMatRowSizeNC(m), zMatColSizeNC(qnull) ) ) ) goto TERMINATE;
    zMulMatMat( m, qnull, zero_check );
    if( !zMatIsTol( zero_check, tol ) ){
      eprintf( "null space unsatisfied (maximum error = %g)\n", zMatElemAbsMax( zero_check, NULL, NULL ) );
      goto TERMINATE;
    }
  }
  result = true;
 TERMINATE:
  zMatFreeAtOnce( 4, l, q, qnull, zero_check );
  return result;
}

/* linearly dependent rows in the middle and zero rows in full-sized LQ decomposition. */
bool assert_mat_decomp_lq_full_dependent_rows(void)
{
  zMat m[5];
  const int rank[] = { 2, 2, 1, 3, 0 };
  const int num = sizeof(rank) / sizeof(int);
  int i;
  bool result = false;
  const double tol = 1.0e-12;

  m[0] = zMatCreateList( 3, 3, /* the second row is dependent on the first */
    1.0, 0.0, 0.0,
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0 );
  m[1] = zMatCreateList( 3, 4, /* the second row is dependent on the first */
    1.0, 2.0, 0.0, 0.0,
    2.0, 4.0, 0.0, 0.0,
    0.0, 0.0, 1.0, 0.0 );
  m[2] = zMatCreateList( 2, 3, /* the first row is zero */
    0.0, 0.0, 0.0,
    0.0, 1.0, 0.0 );
  m[3] = zMatCreateList( 4, 3, /* row-long case: the second row is dependent on the first */
    1.0, 0.0, 0.0,
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 0.0, 1.0 );
  m[4] = zMatAlloc( 3, 4 ); /* zero matrix */
  for( i=0; i<num; i++ )
    if( !m[i] ) goto TERMINATE;
  zMatZero( m[4] );
  result = true;
  for( i=0; i<num; i++ )
    if( !check_mat_decomp_lq_full( m[i], rank[i], tol ) ){
      eprintf( "failed for case %d (%d x %d)\n", i, zMatRowSizeNC(m[i]), zMatColSizeNC(m[i]) );
      result = false;
    }
 TERMINATE:
  for( i=0; i<num; i++ ) zMatFree( m[i] );
  return result;
}

/* check if rank detection of full-sized LQ decomposition is independent of the scale of the matrix. */
bool assert_mat_decomp_lq_full_scale(void)
{
  zMat m[2];
  const double scale[] = { 1.0e-12, 1.0, 1.0e8 };
  const int nscale = sizeof(scale) / sizeof(double);
  int i, k;
  bool result = true;

  for( k=0; k<nscale; k++ ){
    m[0] = zMatCreateList( 3, 4, /* column-long case: rank 2 (the second row is slightly independent) */
      1.0, 2.0, 3.0, 4.0,
      2.0, 4.0, 6.0, 8.000001,
      3.0, 6.0, 9.0, 12.0 );
    m[1] = zMatCreateList( 4, 3, /* row-long case: rank 2 (the second row is slightly independent) */
      1.0, 2.0, 3.0,
      2.0, 4.0, 6.000001,
      3.0, 6.0, 9.0,
      4.0, 8.0, 12.0 );
    if( !m[0] || !m[1] ){
      zMatFreeAtOnce( 2, m[0], m[1] );
      return false;
    }
    for( i=0; i<2; i++ ){
      zMatMulDRC( m[i], scale[k] );
      if( !check_mat_decomp_lq_full( m[i], 2, 1.0e-12 * zMax( scale[k], 1.0 ) ) ){
        eprintf( "failed for scale = %g (%d x %d)\n", scale[k], zMatRowSizeNC(m[i]), zMatColSizeNC(m[i]) );
        result = false;
      }
    }
    zMatFreeAtOnce( 2, m[0], m[1] );
  }
  return result;
}

/* a row nearly dependent on the preceding ones must not be chosen as a pivot before an independent one;
 * otherwise, the noise in the orthogonalization amplified by the small residual of the row makes the
 * other dependent rows look independent. */
void generate_matrix_nearly_dependent_row(zMat m, double delta)
{
  zMat b;
  double c0, c1, c2;
  int i, j;

  b = zMatAlloc( 3, zMatColSizeNC(m) ); /* rank 3 */
  zMatRandUniform( b, -1, 1 );
  for( j=0; j<zMatColSizeNC(m); j++ ){
    zMatSetElemNC( m, 0, j, zMatElemNC(b,0,j) );
    zMatSetElemNC( m, 1, j, zMatElemNC(b,1,j) );
    zMatSetElemNC( m, 2, j, zMatElemNC(b,0,j) + zMatElemNC(b,1,j) + delta * zMatElemNC(b,2,j) );
  }
  for( i=3; i<zMatRowSizeNC(m); i++ ){ /* linear combinations of the three rows of b */
    c0 = zRandF( -1, 1 );
    c1 = zRandF( -1, 1 );
    c2 = zRandF( -1, 1 );
    for( j=0; j<zMatColSizeNC(m); j++ )
      zMatSetElemNC( m, i, j, c0*zMatElemNC(b,0,j) + c1*zMatElemNC(b,1,j) + c2*zMatElemNC(b,2,j) );
  }
  zMatFree( b );
}

bool assert_mat_decomp_lq_pivot(int n)
{
  zMat m[2], l, q;
  int i, k, rank;
  bool result = true;

  m[0] = zMatAlloc( 8, 5 ); /* row-long case */
  m[1] = zMatAlloc( 5, 8 ); /* column-long case */
  l = zMatAlloc( 8, 8 );
  q = zMatAlloc( 8, 8 );
  if( !m[0] || !m[1] || !l || !q ){
    result = false;
    goto TERMINATE;
  }
  for( i=0; i<n; i++ ){
    generate_matrix_nearly_dependent_row( m[0], 1.0e-7 );
    generate_matrix_nearly_dependent_row( m[1], 1.0e-7 );
    for( k=0; k<2; k++ ){
      zMatSetSize( l, zMatRowSizeNC(m[k]), zMatMinSize(m[k]) );
      zMatSetSize( q, zMatMinSize(m[k]), zMatColSizeNC(m[k]) );
      if( ( rank = test_lq( m[k], l, q ) ) != 3 ){
        eprintf( "zMatDecompLQ (%d x %d): rank = %d (expected 3)\n", zMatRowSizeNC(m[k]), zMatColSizeNC(m[k]), rank );
        result = false;
      }
      zMatSetSize( l, zMatRowSizeNC(m[k]), zMatColSizeNC(m[k]) );
      zMatSetSize( q, zMatColSizeNC(m[k]), zMatColSizeNC(m[k]) );
      if( ( rank = test_lq_full( m[k], l, q ) ) != 3 ){
        eprintf( "zMatDecompLQFull (%d x %d): rank = %d (expected 3)\n", zMatRowSizeNC(m[k]), zMatColSizeNC(m[k]), rank );
        result = false;
      }
    }
  }
 TERMINATE:
  zMatFreeAtOnce( 4, m[0], m[1], l, q );
  return result;
}

/* QR decomposition: q r = m, q is column-orthonormal, and r is upper triangular with columns permuted by
 * the index. */
bool assert_mat_decomp_qr(int rowsize, int colsize, int rank_max, int n)
{
  zMat m, q, r, qt, rt;
  zIndex index;
  int i, rank;
  bool result = true;
  const double tol = 1.0e-10;

  m = zMatAlloc( rowsize, colsize );
  q = zMatAlloc( rowsize, zMin( rowsize, colsize ) );
  r = zMatAlloc( zMin( rowsize, colsize ), colsize );
  qt = zMatAlloc( zMin( rowsize, colsize ), rowsize );
  rt = zMatAlloc( colsize, zMin( rowsize, colsize ) );
  index = zIndexCreate( colsize );
  if( !m || !q || !r || !qt || !rt || !index ){
    result = false;
    goto TERMINATE;
  }
  for( i=0; i<n; i++ ){
    zMatResetSize( q );
    zMatResetSize( r );
    generate_matrix_composition( m, zRandI( 1, rank_max ) );
    if( ( rank = zMatDecompQR( m, q, r, index ) ) <= 0 ){
      result = false;
      continue;
    }
    zMatSetSize( qt, rank, rowsize );
    zMatSetSize( rt, colsize, rank );
    zMatTNC( q, qt );
    zMatTNC( r, rt );
    if( !check_matrix_composition( m, q, r, tol * zMax( zMatElemAbsMax( m, NULL, NULL ), 1.0 ) ) ||
        !check_matrix_orthogonality( qt, rank, tol ) ||
        !check_mat_decomp_lq_index( rt, index, rank ) ) result = false;
  }
 TERMINATE:
  zMatFreeAtOnce( 5, m, q, r, qt, rt );
  zIndexFree( index );
  return result;
}

/* check LU decomposition with complete pivoting: the rank, l u = m, l is a lower triangular matrix
 * with rows permuted by index_row, and u is an upper triangular matrix with columns permuted by
 * index_col, the components of which at the pivots are one. */
bool check_mat_decomp_lucp(zMat m, int rank_expected, double tol)
{
  zMat l, u;
  zIndex index_row, index_col;
  int i, k, rank;
  bool result = true;

  if( ( rank = zMatDecompLUCPAlloc( m, &l, &u, &index_row, &index_col ) ) != rank_expected ){
    eprintf( "assigned rank = %d / detected rank = %d\n", rank_expected, rank );
    result = false;
    goto TERMINATE;
  }
  if( rank > 0 && !check_matrix_composition( m, l, u, tol * zMatElemAbsMax( m, NULL, NULL ) ) ) result = false;
  if( !check_mat_decomp_lq_index( l, index_row, rank ) ) result = false;
  for( k=0; k<rank; k++ ){
    if( zMatElemNC(u,k,zIndexElemNC(index_col,k)) != 1 ) result = false;
    for( i=k+1; i<rank; i++ )
      if( zMatElemNC(u,i,zIndexElemNC(index_col,k)) != 0 ) result = false;
  }
  if( !result ) eprintf( "invalid LU decomposition with complete pivoting (%d x %d)\n", zMatRowSizeNC(m), zMatColSizeNC(m) );
 TERMINATE:
  zMatFreeAtOnce( 2, l, u );
  zIndexFree( index_row );
  zIndexFree( index_col );
  return result;
}

/* LU decomposition with complete pivoting for random matrices of known ranks, matrices with nearly
 * dependent rows and columns, and the zero matrix. */
bool assert_mat_decomp_lucp(int rowsize, int colsize, int n)
{
  zMat m, mt;
  int i, rank;
  bool result = true;
  const double tol = 1.0e-11;

  m = zMatAlloc( rowsize, colsize );
  mt = zMatAlloc( colsize, rowsize );
  for( i=0; i<n; i++ ){
    rank = zRandI( 1, zMin( rowsize, colsize ) );
    generate_matrix_composition( m, rank );
    if( !check_mat_decomp_lucp( m, rank, tol ) ) result = false;
    if( zMin( rowsize, colsize ) < 3 ) continue;
    generate_matrix_nearly_dependent_row( m, 1.0e-7 ); /* rank 3 with a nearly dependent row */
    if( !check_mat_decomp_lucp( m, 3, tol ) ) result = false;
    generate_matrix_nearly_dependent_row( mt, 1.0e-7 );
    zMatTNC( mt, m ); /* rank 3 with a nearly dependent column */
    if( !check_mat_decomp_lucp( m, 3, tol ) ) result = false;
  }
  zMatZero( m );
  if( !check_mat_decomp_lucp( m, 0, tol ) ) result = false;
  zMatFreeAtOnce( 2, m, mt );
  return result;
}

/* the lower triangular factor l of m = l q satisfies l l^T = m m^T, as q is orthogonal. */
bool check_mat_decomp_lq_l(zMat m, double tol)
{
  zMat l;
  double norm2 = 0, d, s;
  int i, j, k;
  bool result = true;

  l = zMatClone( m );
  zMatDecompLQ_LDST( l );
  for( i=0; i<zMatRowSizeNC(m); i++ ){
    for( j=i+1; j<zMatColSizeNC(m); j++ )
      if( zMatElemNC(l,i,j) != 0 ) result = false;
    if( ( d = zRawVecSqrNorm( zMatRowBufNC(m,i), zMatColSizeNC(m) ) ) > norm2 ) norm2 = d;
  }
  for( i=0; i<zMatRowSizeNC(m); i++ )
    for( j=0; j<=i; j++ ){
      for( s=0, k=0; k<zMatColSizeNC(m); k++ )
        s += zMatElemNC(l,i,k) * zMatElemNC(l,j,k) - zMatElemNC(m,i,k) * zMatElemNC(m,j,k);
      if( fabs( s ) > tol * norm2 ) result = false;
    }
  zMatFree( l );
  return result;
}

bool assert_mat_decomp_lq_l(int n)
{
  const double scale[] = { 1.0e-150, 1.0, 1.0e150 };
  const int size[][2] = { { 5, 8 }, { 8, 5 }, { 8, 8 }, { 1, 8 }, { 8, 1 } };
  zMat m;
  int i, ks, kz;
  bool result = true;

  for( kz=0; kz<(int)( sizeof(size)/sizeof(size[0]) ); kz++ ){
    m = zMatAlloc( size[kz][0], size[kz][1] );
    for( i=0; i<n; i++ )
      for( ks=0; ks<(int)( sizeof(scale)/sizeof(double) ); ks++ ){
        zMatRandUniform( m, -scale[ks], scale[ks] );
        if( !check_mat_decomp_lq_l( m, 1.0e-13 ) ) result = false;
      }
    if( zMatRowSizeNC(m) >= 3 ){
      generate_matrix_nearly_dependent_row( m, 0 ); /* dependent rows */
      if( !check_mat_decomp_lq_l( m, 1.0e-13 ) ) result = false;
    }
    zMatZero( m );
    if( !check_mat_decomp_lq_l( m, 0 ) ) result = false;
    zMatFree( m );
  }
  return result;
}

int main(void)
{
  const int size_large = 8;
  const int size_small = 5;
  const int rank = 4;
  const int n = 100;

  zRandInit();
  zAssert( zMatDecompCholesky (8x5), assert_mat_decomp_cholesky( size_large, size_small, n ) );
  zAssert( zMatDecompCholesky (8x8), assert_mat_decomp_cholesky( size_large, size_large, n ) );
  zAssert( zMatDecompCholesky (scale-independent rank detection), assert_mat_decomp_cholesky_scale( n ) );
  zAssert( zMatDecompCholesky (indefinite and zero matrices), assert_mat_decomp_cholesky_degenerate() );
  zAssert( zMatDecompLU (5x8), assert_mat_decomp_lu( size_small, size_large, rank, n ) );
  zAssert( zMatDecompLU (8x5), assert_mat_decomp_lu( size_large, size_small, rank, n ) );
  zAssert( zMatDecompLU (8x8), assert_mat_decomp_lu( size_large, size_large, rank, n ) );
  zAssert( zMatDecompLU (dependent columns), assert_mat_decomp_lu_dependent_cols() );
  zAssert( zMatDecompLU (scale-independent rank detection), assert_mat_decomp_lu_scale() );
  zAssert( zMatDecompLUCP (5x8), assert_mat_decomp_lucp( size_small, size_large, n ) );
  zAssert( zMatDecompLUCP (8x5), assert_mat_decomp_lucp( size_large, size_small, n ) );
  zAssert( zMatDecompLUCP (8x8), assert_mat_decomp_lucp( size_large, size_large, n ) );
  zAssert( zMatDecompLQ (5x8), assert_mat_decomp_lq_one( size_small, size_large, size_small, n ) );
  zAssert( zMatDecompLQ (8x5), assert_mat_decomp_lq_one( size_large, size_small, size_small, n ) );
  zAssert( zMatDecompLQ (8x8), assert_mat_decomp_lq_one( size_large, size_large, size_small, n ) );
  zAssert( zMatDecompLQ (row-long zero-matrix), assert_mat_decomp_lq_zero( size_large, size_small ) );
  zAssert( zMatDecompLQ (column-long zero-matrix), assert_mat_decomp_lq_zero( size_small, size_large ) );
  zAssert( zMatDecompLQ (row compactions), assert_mat_decomp_lq_dependent_rows() );
  zAssert( zMatDecompLQ (error rejection in compactions), assert_mat_decomp_lq_rank() );
  zAssert( zMatDecompLQ (scale-independent rank detection), assert_mat_decomp_lq_scale() );
  zAssert( zMatDecompLQ (ill-conditioned matrices), assert_mat_decomp_lq_illcond() );
  zAssert( zMatDecompLQ + zMatDecompLQFull (nearly dependent rows), assert_mat_decomp_lq_pivot( n ) );
  zAssert( zMatDecompLQReorth (ill-conditioned column-long matrices), assert_mat_decomp_lq_reorth( 1000 ) );
  zAssert( zMatDecompLQFull (5x8), assert_mat_decomp_lq_full_one( size_small, size_large, size_small, n ) );
  zAssert( zMatDecompLQFull (8x5), assert_mat_decomp_lq_full_one( size_large, size_small, size_small, n ) );
  zAssert( zMatDecompLQFull (8x8), assert_mat_decomp_lq_full_one( size_large, size_large, size_small, n ) );
  zAssert( zMatDecompLQFull + zMatDecompLQNull (dependent rows), assert_mat_decomp_lq_full_dependent_rows() );
  zAssert( zMatDecompLQFull + zMatDecompLQNull (scale-independent rank detection), assert_mat_decomp_lq_full_scale() );
  zAssert( zMatDecompLQNull (5x8), assert_mat_decomp_lq_nullspace( size_small, size_large, rank, n ) );
  zAssert( zMatDecompLQNull (8x5), assert_mat_decomp_lq_nullspace( size_large, size_small, rank, n ) );
  zAssert( zMatDecompLQ_LDST, assert_mat_decomp_lq_l( n ) );
  zAssert( zMatDecompQR (5x8), assert_mat_decomp_qr( size_small, size_large, size_small, n ) );
  zAssert( zMatDecompQR (8x5), assert_mat_decomp_qr( size_large, size_small, size_small, n ) );
  return 0;
}
