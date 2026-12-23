/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mat_inv - determinant, inverse matrix and Moore-Penrose inverse matrix.
 */

#include <zm/zm_le.h>

/* determinant of matrix (destructive). */
double zMatDetDST(zMat m, zIndex idx)
{
  int i, j, k, p, q;
  double det = 1.0;

  zIndexOrder( idx, 0 );
  for( i=0; i<zMatRowSizeNC(m); i++ ){
    p = zIndexElemNC( idx, i );
    if( p != zMatPivoting( m, idx, i, i ) ){
      det = -det;
      p = zIndexElemNC( idx, i );
    }
    if( zMatElemNC( m, p, i ) == 0 ) return 0; /* singular */
    det *= zMatElemNC( m, p, i );
    for( j=i+1; j<zMatRowSizeNC(m); j++ ){
      q = zIndexElemNC( idx, j );
      for( k=i+1; k<zMatRowSizeNC(m); k++ )
        zMatElemNC(m,q,k) -=
          zMatElemNC(m,p,k) / zMatElemNC(m,p,i) * zMatElemNC(m,q,i);
    }
  }
  return det;
}

/* determinant of matrix. */
double zMatDet(const zMat m)
{
  double det = 0;
  zMat mcp;
  zIndex idx;

  if( !zMatIsSqr( m ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return 0;
  }
  mcp = zMatClone( m );
  idx = zIndexCreate( zMatRowSizeNC(m) );
  if( mcp && idx )
    det = zMatDetDST( mcp, idx );

  zMatFree( mcp );
  zIndexFree( idx );
  return det;
}

/* adjoint matrix. */
zMat zMatAdj(const zMat m, zMat adj)
{
  int i, j, k, l, u, v;
  zMat smat;
  zIndex idx;

  if( !zMatIsSqr( m ) || !zMatIsSqr( adj ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( !zMatSizeEqual( m, adj ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  smat = zMatAllocSqr( zMatRowSizeNC(m)-1 );
  idx = zIndexCreate( zMatRowSizeNC(smat) );
  if( !smat || !idx ){
    ZALLOCERROR();
    adj = NULL;
    goto TERMINATE;
  }
  for( i=0; i<zMatRowSizeNC(m); i++ ){
    for( j=0; j<zMatColSizeNC(m); j++ ){
      for( k=u=0; k<zMatRowSizeNC(m); k++ ){
        if( k == i ) continue;
        for( l=v=0; l<zMatColSizeNC(m); l++ ){
          if( l == j ) continue;
          zMatSetElemNC( smat, u, v, zMatElemNC(m,k,l) );
          v++;
	}
        u++;
      }
      zMatSetElemNC( adj, j, i,
        (i+j)%2 ? -zMatDetDST( smat, idx ) : zMatDetDST( smat, idx ) );
    }
  }
 TERMINATE:
  zMatFree( smat );
  zIndexFree( idx );
  return adj;
}

/* inner operation of zMulInvMatMat and zMulMatInvMat. */
static zMat _zMulInvMat(const zMat m1, const zMat m2, zMat m, zIndex idx, zVec s)
{
  int i, j, k;
  int n, p, q;
  double head, tol;
  double x;

  n = zMatRowSizeNC( m );
  zMatMatBalancingDST( m1, m2, s );
  tol = zTOL * zMatElemAbsMax( m1, NULL, NULL );
  /* forward elimination */
  for( i=0; i<n; i++ ){
    p = zMatPivoting( m1, idx, i, i );
    if( !( fabs( head = zMatElemNC(m1,p,i) ) > tol ) ){
      ZRUNERROR( ZM_ERR_MAT_SINGULAR );
      return NULL;
    }
    head = 1.0 / head;
    zMatSetElemNC( m1, p, i, 1 );
    for( j=i+1; j<n; j++ )
      zMatElemNC(m1,p,j) *= head;
    for( j=0; j<zMatColSizeNC(m2); j++ )
      zMatElemNC(m2,p,j) *= head;
    for( j=i+1; j<n; j++ ){
      q = zIndexElemNC( idx, j );
      head = zMatElemNC(m1,q,i);
      for( k=i+1; k<n; k++ )
        zMatElemNC(m1,q,k) -= zMatElemNC(m1,p,k) * head;
      for( k=0; k<zMatColSizeNC(m2); k++ )
        zMatElemNC(m2,q,k) -= zMatElemNC(m2,p,k) * head;
      zMatSetElemNC( m1, q, i, 0 );
    }
  }
  /* backward elimination */
  for( i=n-1; i>=0; i-- ){
    p = zIndexElemNC( idx, i );
    for( j=0; j<zMatColSizeNC(m2); j++ ){
      x = zMatElemNC( m2, p, j );
      for( k=n-1; k>i; k-- )
        x -= zMatElemNC(m1,p,k)*zMatElemNC(m,k,j);
      zMatSetElemNC( m, i, j, x );
    }
  }
  if( s )
    for( i=0; i<n; i++ )
      zRawVecMulDRC( zMatRowBuf(m,i), zVecElem(s,i), zMatColSizeNC(m) );
  return m;
}

/* multiplication of an inverse matrix and another matrix without checking sizes. */
zMat _zMulInvMatMatNC(const zMat m1, const zMat m2, zMat m)
/* m = m1^-1 m2 */
{
  zMat mcp1, mcp2;
  zVec s;
  zIndex idx;

  mcp1 = zMatClone( m1 );
  mcp2 = zMatClone( m2 );
  idx = zIndexCreate( zMatRowSizeNC(m1) );
  s = zVecAlloc( zMatRowSizeNC(m1) );
  if( !mcp1 || !mcp2 || !idx || !s ||
      !_zMulInvMat( mcp1, mcp2, m, idx, s ) ) m = NULL;

  zMatFree( mcp1 );
  zMatFree( mcp2 );
  zIndexFree( idx );
  zVecFree( s );
  return m;
}

/* multiplication of an inverse matrix and another matrix. */
zMat zMulInvMatMat(const zMat m1, const zMat m2, zMat m)
/* m = m1^-1 m2 */
{
  if( !zMatIsSqr(m1) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( zMatColSize(m1) != zMatRowSize(m2) || !zMatSizeEqual(m2,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return _zMulInvMatMatNC( m1, m2, m );
}

/* multiplication of a matrix and an inverse matrix. */
zMat zMulMatInvMat(const zMat m1, const zMat m2, zMat m)
/* m = m1 m2^-1 */
{
  zMat mcp1, mcp2, mcp;
  zVec s;
  zIndex idx;

  if( !zMatIsSqr(m2) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( zMatRowSize(m1) != zMatColSize(m2) || !zMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  mcp1 = zMatAlloc( zMatColSizeNC(m1), zMatRowSizeNC(m1) );
  mcp2 = zMatAlloc( zMatColSizeNC(m2), zMatRowSizeNC(m2) );
  mcp  = zMatAlloc( zMatColSizeNC(m), zMatRowSizeNC(m) );
  idx = zIndexCreate( zMatRowSizeNC(m2) );
  s = zVecAlloc( zMatRowSizeNC(m2) );
  if( !mcp1 || !mcp2 || !mcp || !idx || !s ) goto TERMINATE;
  zMatTNC( m1, mcp1 );
  zMatTNC( m2, mcp2 );
  if( _zMulInvMat( mcp2, mcp1, mcp, idx, s ) )
    zMatTNC( mcp, m );
  else
    m = NULL;

 TERMINATE:
  zMatFree( mcp1 );
  zMatFree( mcp2 );
  zMatFree( mcp );
  zIndexFree( idx );
  zVecFree( s );
  return m;
}

/* inverse matrix. */
zMat zMatInv(const zMat m, zMat im)
{
  if( !zMatIsSqr(m) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( zMatColSize(m) != zMatRowSize(im) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  zMatIdentNC( im );
  return _zMulInvMatMatNC( m, im, im );
}

/* multiplication of an inverse matrix and another matrix and a vector (destructive). */
zMat zMulInvMatMatAndVecDST(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans, zIndex idx, zVec s)
{
  int i, j, k;
  int n, p, q;
  double head, tol;
  double x;

  n = zVecSizeNC( v );
  zMatMatVecBalancingDST( m1, m2, v, s );
  tol = zTOL * zMatElemAbsMax( m1, NULL, NULL );
  /* forward elimination */
  for( i=0; i<n; i++ ){
    p = zMatPivoting( m1, idx, i, i );
    if( !( fabs( head = zMatElemNC(m1,p,i) ) > tol ) ){
      ZRUNERROR( ZM_ERR_MAT_SINGULAR );
      return NULL;
    }
    head = 1.0 / head;
    zMatSetElemNC( m1, p, i, 1 );
    for( j=i+1; j<n; j++ )
      zMatElemNC(m1,p,j) *= head;
    for( j=0; j<zMatColSizeNC(m2); j++ )
      zMatElemNC(m2,p,j) *= head;
    zVecElemNC(v,p) *= head;
    for( j=i+1; j<n; j++ ){
      q = zIndexElemNC( idx, j );
      head = zMatElemNC(m1,q,i);
      for( k=i+1; k<n; k++ )
        zMatElemNC(m1,q,k) -= zMatElemNC(m1,p,k) * head;
      for( k=0; k<zMatColSizeNC(m2); k++ )
        zMatElemNC(m2,q,k) -= zMatElemNC(m2,p,k) * head;
      zVecElemNC(v,q) -= zVecElemNC(v,p) * head;
      zMatSetElemNC( m1, q, i, 0 );
    }
  }
  /* backward elimination */
  for( i=n-1; i>=0; i-- ){
    p = zIndexElemNC( idx, i );
    for( j=0; j<zMatColSizeNC(m2); j++ ){
      x = zMatElemNC( m2, p, j );
      for( k=n-1; k>i; k-- )
        x -= zMatElemNC(m1,p,k)*zMatElemNC(mat_ans,k,j);
      zMatSetElemNC( mat_ans, i, j, x );
    }
    x = zVecElemNC( v, p );
    for( j=n-1; j>i; j-- )
      x -= zMatElemNC(m1,p,j)*zVecElemNC(vec_ans,j);
    zVecSetElemNC( vec_ans, i, x );
  }
  if( s ){
    for( i=0; i<n; i++ )
      zRawVecMulDRC( zMatRowBuf(mat_ans,i), zVecElem(s,i), zMatColSizeNC(mat_ans) );
    zVecAmpDRC( vec_ans, s );
  }
  return m1;
}

/* multiplication of an inverse matrix and another matrix and a vector without checking sizes. */
zMat zMulInvMatMatAndVecNC(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans)
{
  zMat mcp1, mcp2;
  zVec vcp, s;
  zIndex idx;

  mcp1 = zMatClone( m1 );
  mcp2 = zMatClone( m2 );
  vcp  = zVecClone( v );
  idx = zIndexCreate( zMatRowSizeNC(m1) );
  s = zVecAlloc( zMatRowSizeNC(m1) );
  if( !mcp1 || !mcp2 || !vcp || !idx || !s ||
      !zMulInvMatMatAndVecDST( mcp1, mcp2, vcp, mat_ans, vec_ans, idx, s ) ) mat_ans = NULL;

  zMatFree( mcp1 );
  zMatFree( mcp2 );
  zVecFree( vcp );
  zIndexFree( idx );
  zVecFree( s );
  return mat_ans;
}

/* multiplication of inverse matrix and matrix. */
zMat zMulInvMatMatAndVec(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans)
{
  if( !zMatIsSqr(m1) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( zMatColSize(m1) != zMatRowSize(m2) || !zMatSizeEqual(m2,mat_ans) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  if( !zMatColVecSizeEqual( m1, v ) || !zVecSizeEqual( v, vec_ans ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  return zMulInvMatMatAndVecNC( m1, m2, v, mat_ans, vec_ans );
}

/* inverse matrix by Hotelling's method. */
zMat zMatInvHotelling(const zMat m, zMat im, double tol, int iter)
{
  int i, j;
  zMat im2, tmp, mc, mn;

  if( !zMatIsSqr( m ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( !zMatSizeEqual( m, im ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  im2 = zMatAllocSqr( zMatRowSizeNC(m) );
  tmp = zMatAllocSqr( zMatRowSizeNC(m) );
  if( !im2 || !tmp ){
    ZALLOCERROR();
    im = NULL;
    goto TERMINATE;
  }

  zMatT( m, im );
  zMatDivDRC( im, zMatSqrNorm(m) );
  ZM_ITER_INIT( iter );
  for( mc=im, mn=im2, i=0; i<iter; i++ ){
    /* update */
    zMulMatMatNC( m, mc, mn );
    zMulMatMatNC( mc, mn, tmp );
    zMatMul( mc, 2, mn );
    zMatSubNCDRC( mn, tmp );
    /* evaluate */
    zMulMatMatNC( m, mn, tmp );
    for( j=0; j<zMatRowSizeNC(tmp); j++ )
      zMatElemNC(tmp,j,j) -= 1.0;
    if( zMatIsTol( tmp, tol ) ){
      if( mc != im ) zMatCopy( mc, im );
      goto TERMINATE;
    }
    /* swap working memory */
    zSwap( zMat, mc, mn );
  }
  ZM_ITER_WARN( iter );

 TERMINATE:
  zMatFree( im2 );
  zMatFree( tmp );
  return im;
}

/* Moore-Penrose inverse matrix */

/* The MP-inverse matrix of m is found with the LQ decomposition m = L Q by zMatDecompLQReorth(), where L
 * is column-full-rank and Q has orthonormal rows, as m# = Q^T L#. If L is square, L# = L^-1 is found by forward substitution.
 * Otherwise, L# = ( L^T L )^-1 L^T is found with the QR decomposition L = H^T ( R^T O )^T, which is
 * obtained by the Householder LQ decomposition of L^T, as L# b = R^-1 ( H b )_upper. The normal matrix
 * L^T L, which squares the condition number, is not formed. The rank is detected only in the LQ
 * decomposition of m, and is not checked again in the QR decomposition of L. */

/* y = L# b for the left factor L of the LQ decomposition with the row index, where b is regarded as the
 * identity matrix if it is the null pointer. h, d and v are workspace used only for a non-square L. */
static bool _zMulMPInvLMat(const zMat l, const zIndex index, const zMat b, zMat h, double d[], double v[], zMat y)
{
  int i, j, k, p, r, rank, n;
  double e;

  r = zMatRowSizeNC(l);
  rank = zMatColSizeNC(l);
  n = zMatColSizeNC(y);
  if( rank == r ){ /* forward substitution, where the rows of l permuted by index form a lower triangular matrix */
    for( j=0; j<n; j++ )
      for( i=0; i<r; i++ ){
        p = zIndexElemNC(index,i);
        e = b ? zMatElemNC(b,p,j) : ( p == j ? 1 : 0 );
        for( k=0; k<i; k++ ) e -= zMatElemNC(l,p,k) * zMatElemNC(y,k,j);
        zMatSetElemNC( y, i, j, e / zMatElemNC(l,p,i) );
      }
    return true;
  }
  zMatTNC( l, h );
  if( !_zMatHouseholderLQ( h, d, false ) ) return false;
  for( j=0; j<n; j++ ){
    for( i=0; i<r; i++ )
      v[i] = b ? zMatElemNC(b,i,j) : ( i == j ? 1 : 0 );
    _zMatHouseholderApply( h, d, v, true );
    for( i=rank-1; i>=0; i-- ){ /* R y_j = ( H b_j )_upper, where R^T is stored in the lower part of h */
      e = v[i];
      for( k=i+1; k<rank; k++ ) e -= zMatElemNC(h,k,i) * zMatElemNC(y,k,j);
      zMatSetElemNC( y, i, j, e / d[i] );
    }
  }
  return true;
}

/* x = m# b, where b is regarded as the identity matrix if it is the null pointer. if mn is not the null
 * pointer, the null-space projector mn = m# m - I is also found. b and x can be the same matrix.
 * it returns the rank of m, or -1 if it fails. */
static int _zMulMPInvMatMat(const zMat m, const zMat b, zMat x, zMat mn)
{
  int i, r, rank;
  zMat l = NULL, q = NULL, h = NULL, y = NULL;
  zIndex index = NULL;
  zVec w = NULL;

  r = zMatRowSizeNC(m);
  l = zMatAlloc( r, zMatMinSize(m) );
  q = zMatAlloc( zMatMinSize(m), zMatColSizeNC(m) );
  index = zIndexCreate( r );
  if( !l || !q || !index ){
    ZALLOCERROR();
    rank = -1;
    goto TERMINATE;
  }
  if( ( rank = zMatDecompLQReorth( m, l, q, index ) ) <= 0 ){
    if( rank == 0 ){ /* m# = O */
      zMatZero( x );
      if( mn ){
        zMatZero( mn );
        for( i=0; i<zMatRowSizeNC(mn); i++ ) zMatSetElemNC( mn, i, i, -1.0 );
      }
    }
    goto TERMINATE;
  }
  y = zMatAlloc( rank, zMatColSizeNC(x) );
  if( rank < r ){
    h = zMatAlloc( rank, r );
    w = zVecAlloc( rank + r );
  }
  if( !y || ( rank < r && ( !h || !w ) ) ){
    ZALLOCERROR();
    rank = -1;
    goto TERMINATE;
  }
  if( !_zMulMPInvLMat( l, index, b, h, w ? zVecBufNC(w) : NULL, w ? zVecBufNC(w) + rank : NULL, y ) ){
    ZRUNERROR( ZM_ERR_MAT_SINGULAR );
    rank = -1;
    goto TERMINATE;
  }
  zMulMatTMatNC( q, y, x );
  if( mn ){
    zMulMatTMatNC( q, q, mn );
    for( i=0; i<zMatRowSizeNC(mn); i++ ) zMatElemNC(mn,i,i) -= 1.0;
  }
 TERMINATE:
  zMatFreeAtOnce( 4, l, q, h, y );
  zIndexFree( index );
  zVecFree( w );
  return rank;
}

/* Moore-Penrose's inverse matrix. */
int zMatMPInv(const zMat m, zMat mp)
{
  if( !zMatRowColSizeEqual( m, mp ) || !zMatRowColSizeEqual( mp, m ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return -1;
  }
  return _zMulMPInvMatMat( m, NULL, mp, NULL );
}

/* Moore-Penrose's inverse matrix with its null space. */
int zMatMPInvNull(const zMat m, zMat mp, zMat mn)
{
  if( !zMatRowColSizeEqual( m, mp ) || !zMatRowColSizeEqual( mp, m ) ||
      !zMatIsSqr( mn ) || !zMatRowColSizeEqual( mn, m ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return -1;
  }
  return _zMulMPInvMatMat( m, NULL, mp, mn );
}

/* multiply Moore-Penrose's inverse matrix from the left side to another matrix. */
zMat zMulMPInvMatMat(const zMat m1, const zMat m2, zMat m)
{
  if( !zMatRowSizeEqual( m1, m2 ) || !zMatRowColSizeEqual( m, m1 ) || !zMatColSizeEqual( m, m2 ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return _zMulMPInvMatMat( m1, m2, m, NULL ) < 0 ? NULL : m;
}

/* Penrose's iterative algorithm */

/* internal call of Moore-Penrose inverse matrix based on Penrose's iterative algorithm. */
static int _zMatMPInvPenrose(const zMat m, zMat mp)
{
  zMat b, c, c2, cb;
  double trace = 0;
  int rank = 0;

  b = zMatAllocSqr( zMatColSizeNC(m) );
  c = zMatAllocSqr( zMatColSizeNC(m) );
  c2 = zMatAllocSqr( zMatColSizeNC(m) );
  cb = zMatAllocSqr( zMatColSizeNC(m) );
  if( !b || !c || !c2 || !cb ) goto TERMINATE;

  zMulMatTMatNC( m, m, b );
  zMatIdentNC( c2 );
  zMatCopyNC( b, cb );
  for( rank=1; !zMatIsTiny(cb); rank++ ){
    zMatCopyNC( c2, c );
    trace = zMatTraceNC( cb );
    zMatIdentNC( c2 );
    zMatMulNCDRC( c2, trace / rank );
    zMatSubNCDRC( c2, cb );
    zMulMatMatNC( c2, b, cb );
  }
  zMatMulNCDRC( c, --rank / trace );
  zMulMatMatTNC( c, m, mp );
 TERMINATE:
  zMatFreeAtOnce( 4, b, c, c2, cb );
  return rank;
}

/* Moore-Penrose inverse matrix based on Penrose's iterative algorithm. */
int zMatMPInvPenrose(const zMat m, zMat mp)
{
  int rank;

  if( zMatColSizeNC(m) > zMatRowSizeNC(m) ){
    zMatTDRC( m );
    zMatTDRC( mp );
    rank = _zMatMPInvPenrose( m, mp );
    zMatTDRC( m );
    zMatTDRC( mp );
  } else
    rank = _zMatMPInvPenrose( m, mp );
  return rank;
}
