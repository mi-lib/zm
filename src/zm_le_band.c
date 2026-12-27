/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_le_band - linear equation: band matrix equation.
 */

#include <zm/zm_le.h>

/* tridiagonal equation solver based on Gaussian elimination with partial pivoting (destructive).
 * At the i-th step, the i-th row (with the components at the columns i and i+1) and the (i+1)-th row
 * (with the components at the columns i, i+1 and i+2) are compared, and the one with the larger
 * absolute component at the column i is chosen as the pivot row. The resulting upper triangular matrix
 * has two superdiagonals due to the row exchanges, whose components are stored in a (the first) and
 * ans (the second), while the diagonal components are stored in b. c is not modified. */
zVec zLETridiagSolveDST(zVec a, zVec b, zVec c, zVec d, zVec ans)
{
  int i, n;
  double p0, p1, p2, pd, q0, q1, q2, qd, c_cur, x;

  if( ( n = zVecSizeNC(b) ) == 0 ) return ans;
  c_cur = n > 1 ? zVecElemNC(c,0) : 0; /* superdiagonal component of the current row */
  for( i=0; i<n-1; i++ ){
    if( fabs( zVecElemNC(a,i+1) ) > fabs( zVecElemNC(b,i) ) ){ /* exchange the rows */
      p0 = zVecElemNC(a,i+1); p1 = zVecElemNC(b,i+1); p2 = i < n-2 ? zVecElemNC(c,i+1) : 0; pd = zVecElemNC(d,i+1);
      q0 = zVecElemNC(b,i);   q1 = c_cur;             q2 = 0;                               qd = zVecElemNC(d,i);
    } else{
      p0 = zVecElemNC(b,i);   p1 = c_cur;             p2 = 0;                               pd = zVecElemNC(d,i);
      q0 = zVecElemNC(a,i+1); q1 = zVecElemNC(b,i+1); q2 = i < n-2 ? zVecElemNC(c,i+1) : 0; qd = zVecElemNC(d,i+1);
    }
    if( p0 == 0 ){
      ZRUNERROR( ZM_ERR_MAT_SINGULAR );
      return NULL;
    }
    /* the i-th row of the upper triangular matrix (a(i) is not used any more) */
    zVecSetElemNC( b, i, p0 );
    zVecSetElemNC( a, i, p1 );
    zVecSetElemNC( ans, i, p2 );
    zVecSetElemNC( d, i, pd );
    /* elimination of the other row, which becomes the (i+1)-th row */
    zVecSetElemNC( b, i+1, q1 - p1 / p0 * q0 );
    c_cur = q2 - p2 / p0 * q0;
    zVecSetElemNC( d, i+1, qd - pd / p0 * q0 );
  }
  if( zVecElemNC(b,n-1) == 0 ){
    ZRUNERROR( ZM_ERR_MAT_SINGULAR );
    return NULL;
  }
  /* backward substitution, where the i-th component of ans stores the second superdiagonal component
   * of the i-th row until it is overwritten by the answer. */
  zVecSetElemNC( ans, n-1, zVecElemNC(d,n-1) / zVecElemNC(b,n-1) );
  for( i=n-2; i>=0; i-- ){
    x = zVecElemNC(d,i) - zVecElemNC(a,i) * zVecElemNC(ans,i+1);
    if( i < n-2 && zVecElemNC(ans,i) != 0 )
      x -= zVecElemNC(ans,i) * zVecElemNC(ans,i+2);
    zVecSetElemNC( ans, i, x / zVecElemNC(b,i) );
  }
  return ans;
}

/* tridiagonal equation solver. */
zVec zLETridiagSolve(const zVec a, const zVec b, const zVec c, const zVec d, zVec ans)
{
  zVec acp, bcp, dcp;

  if( !zVecSizeEqual(a,b) || !zVecSizeEqual(b,c) ||
      !zVecSizeEqual(c,d) || !zVecSizeEqual(d,ans) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return NULL;
  }
  acp = zVecClone( a );
  bcp = zVecClone( b );
  dcp = zVecClone( d );
  if( acp && bcp && dcp )
    ans = zLETridiagSolveDST( acp, bcp, c, dcp, ans );
  zVecFreeAtOnce( 3, acp, bcp, dcp );
  return ans;
}

/* Cholesky decomposition of a symmetric band matrix.
 * At the i-th step, the i-th row of U is fixed, and its contribution is subtracted from the following
 * rows, where only contiguous components are accessed. The original diagonal component, which has been
 * overwritten, is the sum of the pivot and the squares of the components of U in the same column. */
bool zMatBandDecompCholesky(const zMat m, zMat u)
{
  int i, j, k, n, w;
  double *up, *vp, d;

  if( !zMatSizeEqual( m, u ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return false;
  }
  if( m != u ) zMatCopyNC( m, u );
  n = zMatRowSizeNC(u);
  for( i=0; i<n; i++ ){
    up = zMatRowBufNC(u,i);
    w = zMin( zMatColSizeNC(u), n - i ); /* number of components in the i-th row */
    for( d=up[0], k=1; k<zMatColSizeNC(u) && k<=i; k++ )
      d += zSqr( zMatElemNC(u,i-k,k) );
    if( !( up[0] > zTOL * d ) ) return false; /* including not-a-number */
    up[0] = sqrt( up[0] );
    for( k=1; k<w; k++ ) up[k] /= up[0];
    for( k=1; k<w; k++ ){ /* faster than zRawVecCatDRC(), since the vectors are short */
      vp = zMatRowBufNC(u,i+k);
      for( d=up[k], j=k; j<w; j++ ) vp[j-k] -= d * up[j];
    }
  }
  return true;
}

/* a solver for U^T U x = b with the Cholesky factor U of a symmetric band matrix. */
zVec zLEBandSolveCholesky(const zMat u, const zVec b, zVec ans)
{
  int i, k, n, w;
  double *up, *xp, x;

  if( !zMatRowVecSizeEqual( u, b ) || !zVecSizeEqual( b, ans ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  if( b != ans ) zVecCopyNC( b, ans );
  n = zMatRowSizeNC(u);
  for( i=0; i<n; i++ ){ /* forward substitution */
    up = zMatRowBufNC(u,i);
    xp = zVecBufNC(ans) + i;
    w = zMin( zMatColSizeNC(u), n - i );
    x = ( xp[0] /= up[0] );
    for( k=1; k<w; k++ ) xp[k] -= up[k] * x;
  }
  for( i=n-1; i>=0; i-- ){ /* backward substitution */
    up = zMatRowBufNC(u,i);
    xp = zVecBufNC(ans) + i;
    w = zMin( zMatColSizeNC(u), n - i );
    for( x=xp[0], k=1; k<w; k++ ) x -= up[k] * xp[k];
    xp[0] = x / up[0];
  }
  return ans;
}
