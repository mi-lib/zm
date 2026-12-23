/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mat_decomp_schur - matrix decomposition: Hessenberg matrix and real Schur decomposition.
 */

#include <zm/zm_mat_decomp.h>

/* Hessenberg matrix using Householder transformation. */
zMat zMatToHessenberg(const zMat m, zMat h, zMat p)
{
  int n, k, i, len;
  double s;
  zVec nu, w;

  if( !zMatIsSqr( m ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( h ){
    if( !zMatSizeEqual( m, h ) ){
      ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
      return NULL;
    }
    zMatCopyNC( m, h );
  } else
    h = m; /* if h is the null pointer, m is directly transformed. */
  /* transformation matrix */
  if( p && !zMatSizeEqual( h, p ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  if( p ) zMatIdentNC( p );
  n = zMatRowSizeNC(h);
  nu = zVecAlloc( n );
  w = zVecAlloc( n );
  if( !nu || !w ){
    h = NULL;
    goto TERMINATE;
  }
  for( k=0; k<n-2; k++ ){
    len = n - k - 1;
    for( i=0; i<len; i++ ) /* the k-th column below the subdiagonal component */
      zVecSetElemNC( w, i, zMatElemNC(h,k+1+i,k) );
    /* a reflection is skipped only if the column is exactly zero. */
    if( !_zMatHouseholderUnitNormal( zVecBuf(w), len, zVecBuf(nu), &s ) ) continue;
    _zMatHouseholderL( h, zVecBuf(nu), len, k+1, k+1, n-1, zVecBuf(w) );
    _zMatHouseholderR( h, zVecBuf(nu), len, k+1, 0, n-1 );
    /* the k-th column is theoretically mapped to s e1. */
    zMatSetElemNC( h, k+1, k, s );
    for( i=k+2; i<n; i++ ) zMatSetElemNC( h, i, k, 0 );
    if( p ) _zMatHouseholderR( p, zVecBuf(nu), len, k+1, 0, n-1 );
  }
 TERMINATE:
  zVecFree( nu );
  zVecFree( w );
  return h;
}

/* eigenvalue analysis by double-shift QR method by J. G. F. Francis. */

/* find the top row of the lowest unreduced block of a Hessenberg matrix. */
static int _zMatEigDQRSplit(zMat h, int r, double norm, bool stagnant)
{
  int l;
  double s, a;

  for( l=r; l>0; l-- ){
    if( ( s = fabs( zMatElemNC(h,l-1,l-1) ) + fabs( zMatElemNC(h,l,l) ) ) == 0 ) s = norm;
    if( ( a = fabs( zMatElemNC(h,l,l-1) ) ) <= DBL_EPSILON * s ||
        ( stagnant && a <= zMatRowSizeNC(h) * DBL_EPSILON * norm ) ){
      zMatSetElemNC( h, l, l-1, 0 );
      break;
    }
  }
  return l;
}

/* one step of implicit double-shift QR iteration (bulge chasing) on an unreduced block.
 * The shifts mu1 and mu2 are the eigenvalues of a 2x2 matrix [a b; c d], which are given by a, d and
 * bc = b c. The first column of (H-mu1 I)(H-mu2 I) = H^2 - (a+d) H + (ad-bc) I is computed with the
 * differences of the diagonal components from a and d in order to avoid cancellation when the shifts are
 * close to the diagonal components (R. S. Martin, G. Peters and J. H. Wilkinson, 1970). */
static void _zMatEigDQRStep(zMat h, zMat z, int l, int r, double a, double d, double bc, double *nu, double *w)
{
  int n, k, nr, cmax, rmin;
  double x[3], sv;

  n = zMatRowSizeNC(h);
  cmax = z ? n - 1 : r;
  rmin = z ? 0 : l;
  x[0] = ( zMatElemNC(h,l,l) - a ) * ( zMatElemNC(h,l,l) - d ) - bc + zMatElemNC(h,l,l+1) * zMatElemNC(h,l+1,l);
  x[1] = zMatElemNC(h,l+1,l) * ( ( zMatElemNC(h,l,l) - a ) + ( zMatElemNC(h,l+1,l+1) - d ) );
  x[2] = zMatElemNC(h,l+1,l) * zMatElemNC(h,l+2,l+1);
  for( k=l; k<r; k++ ){
    nr = _zMin( 3, r - k + 1 );
    if( k > l ){ /* the bulge to be chased */
      x[0] = zMatElemNC(h,k,k-1);
      x[1] = zMatElemNC(h,k+1,k-1);
      x[2] = nr == 3 ? zMatElemNC(h,k+2,k-1) : 0;
    }
    if( !_zMatHouseholderUnitNormal( x, nr, nu, &sv ) ) continue;
    _zMatHouseholderL( h, nu, nr, k, k, cmax, w );
    if( k > l ){
      zMatSetElemNC( h, k, k-1, sv );
      zMatSetElemNC( h, k+1, k-1, 0 );
      if( nr == 3 ) zMatSetElemNC( h, k+2, k-1, 0 );
    }
    _zMatHouseholderR( h, nu, nr, k, rmin, _zMin( k+3, r ) );
    if( z ) _zMatHouseholderR( z, nu, nr, k, 0, n-1 );
  }
}

/* rotate a quasi-upper triangular matrix by a Givens rotation. */
static void _zMatEigDQRRot(zMat t, zMat z, int p, double c, double s)
{
  int i, q = p + 1;
  double a, b;

  for( i=p; i<zMatColSizeNC(t); i++ ){
    a = zMatElemNC(t,p,i);
    b = zMatElemNC(t,q,i);
    zMatSetElemNC( t, p, i, c*a + s*b );
    zMatSetElemNC( t, q, i,-s*a + c*b );
  }
  for( i=0; i<=q; i++ ){
    a = zMatElemNC(t,i,p);
    b = zMatElemNC(t,i,q);
    zMatSetElemNC( t, i, p, c*a + s*b );
    zMatSetElemNC( t, i, q,-s*a + c*b );
  }
  for( i=0; i<zMatRowSizeNC(z); i++ ){
    a = zMatElemNC(z,i,p);
    b = zMatElemNC(z,i,q);
    zMatSetElemNC( z, i, p, c*a + s*b );
    zMatSetElemNC( z, i, q,-s*a + c*b );
  }
}

/* eigenvalues of a deflated 2x2 block. */
static void _zMatEigDQR2x2(zMat h, zMat z, int p, zComplex *e1, zComplex *e2)
{
  double a, b, c, d, hd, disc, q, x, l1, l2, v1, v2, r1, r2;

  a = zMatElemNC(h,p,p);   b = zMatElemNC(h,p,p+1);
  c = zMatElemNC(h,p+1,p); d = zMatElemNC(h,p+1,p+1);
  if( c == 0 ){
    _zComplexCreate( e1, a, 0 );
    _zComplexCreate( e2, d, 0 );
    return;
  }
  hd = 0.5 * ( a - d );
  if( ( disc = hd*hd + b*c ) < 0 ){ /* a pair of complex conjugate eigenvalues */
    d += hd;
    q = sqrt( -disc );
    _zComplexCreate( e1, d, q );
    _zComplexCreate( e2, d,-q );
    return;
  }
  /* real eigenvalues computed without cancellation */
  q = sqrt( disc );
  if( ( x = hd + ( hd >= 0 ? q : -q ) ) == 0 )
    l1 = l2 = d + hd;
  else{
    l1 = d + x;
    l2 = d - ( b / x ) * c;
  }
  if( z ){ /* triangularize the block by the eigenvector for l1 */
    r1 = _zSqr( b ) + _zSqr( l1 - a );
    r2 = _zSqr( l1 - d ) + _zSqr( c );
    if( r1 >= r2 ){
      v1 = b;
      v2 = l1 - a;
    } else{
      v1 = l1 - d;
      v2 = c;
      r1 = r2;
    }
    if( r1 > 0 ){
      r1 = sqrt( r1 );
      _zMatEigDQRRot( h, z, p, v1/r1, v2/r1 );
      zMatSetElemNC( h, p+1, p, 0 );
      l1 = zMatElemNC(h,p,p);
      l2 = zMatElemNC(h,p+1,p+1);
    }
  }
  _zComplexCreate( e1, l1, 0 );
  _zComplexCreate( e2, l2, 0 );
}

/* real Schur form of a matrix by double-shift QR method. */
/* An exceptional shift is applied every ZM_EIGDQR_EXCEPTIONAL_SHIFT iterations after the last
 * deflation, since the iteration can stagnate at any time, e.g., when the shifts become symmetric
 * about the imaginary axis for a block with eigenvalues l and -l, which are not separated by the
 * shifts. The deflation criterion is relaxed after ZM_EIGDQR_STAGNANT iterations. */
#define ZM_EIGDQR_EXCEPTIONAL_SHIFT 10
#define ZM_EIGDQR_STAGNANT          20
bool _zMatSchurDQR(zMat h, zMat z, zCVec eigval, int iter, double *scale, double *norm)
{
  int r, l, its;
  double a, d, bc, w;
  zVec nu, ws;
  bool ret = false;

  nu = zVecAlloc( 3 );
  ws = zVecAlloc( zMatRowSizeNC(h) );
  if( !nu || !ws ) goto TERMINATE;
  *scale = _zMatScalePow2( h );
  if( !zMatToHessenberg( h, NULL, z ) ) goto TERMINATE;
  *norm = zMatNorm( h );
  ZM_ITER_INIT( iter );
  for( r=zMatRowSizeNC(h)-1, its=0; r>=0; ){
    if( ( l = _zMatEigDQRSplit( h, r, *norm, its > ZM_EIGDQR_STAGNANT ) ) == r ){ /* a real eigenvalue */
      zComplexCreate( zCVecElemNC(eigval,r), zMatElemNC(h,r,r), 0 );
      r--;
      its = 0;
      continue;
    }
    if( l == r - 1 ){ /* a 2x2 block */
      _zMatEigDQR2x2( h, z, l, zCVecElemNC(eigval,l), zCVecElemNC(eigval,r) );
      r -= 2;
      its = 0;
      continue;
    }
    if( its >= iter ){
      ZM_ITER_WARN( iter );
      goto TERMINATE;
    }
    if( ++its % ZM_EIGDQR_EXCEPTIONAL_SHIFT == 0 ){
      /* exceptional shift to break a stagnation, which is relative to the last diagonal component */
      w = fabs( zMatElemNC(h,r,r-1) ) + fabs( zMatElemNC(h,r-1,r-2) );
      a = d = zMatElemNC(h,r,r) + 0.75 * w;
      bc = -0.4375 * w * w;
    } else{ /* eigenvalues of the trailing 2x2 block */
      a = zMatElemNC(h,r-1,r-1);
      d = zMatElemNC(h,r,r);
      bc = zMatElemNC(h,r-1,r) * zMatElemNC(h,r,r-1);
    }
    _zMatEigDQRStep( h, z, l, r, a, d, bc, zVecBuf(nu), zVecBuf(ws) );
  }
  ret = true;

 TERMINATE:
  zVecFree( nu );
  zVecFree( ws );
  return ret;
}

/* real Schur decomposition by double-shift QR method. */
bool zMatDecompSchur(const zMat m, zMat t, zMat u, int iter)
{
  zCVec eigval;
  double scale, norm;
  bool ret = false;

  if( !zMatIsSqr( m ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return false;
  }
  if( !zMatSizeEqual( m, t ) || !zMatSizeEqual( m, u ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return false;
  }
  if( !( eigval = zCVecAlloc( zMatRowSizeNC(m) ) ) ) return false;
  zMatCopyNC( m, t );
  if( _zMatSchurDQR( t, u, eigval, iter, &scale, &norm ) ){
    zMatMulDRC( t, scale ); /* exact since scale is a power of two */
    ret = true;
  }
  zCVecFree( eigval );
  return ret;
}
