/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mat_eq - matrix equations: Lyapunov equation and algebraic Riccati equation.
 */

#include <zm/zm_mat_eq.h>

/* ********************************************************** */
/* Lyapunov equation
 * ********************************************************** */

/* Lyapunov equation solver by Kronecker product. */
zMat zLyapunovSolveKronecker(const zMat a, const zMat b, zMat ans)
{
  zVecStruct bvec;
  zVec s, x;
  zMat aw, bt;
  zIndex idx;
  int n, nn, i, j, k;

  if( !zMatIsSqr(a) || !zMatIsSqr(b) || !zMatIsSqr(ans) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( !zMatSizeEqual(a,ans) || !zMatSizeEqual(b,ans) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  n = zMatRowSizeNC(ans);
  nn = n * n;
  bt = zMatAllocSqr( n );
  aw = zMatAllocSqr( nn );
  idx = zIndexCreate( nn );
  s = zVecAlloc( nn );
  x = zVecAlloc( nn );
  if( !bt || !aw || !idx || !s || !x ){
    ans = NULL;
    goto TERMINATE;
  }
  zMatTNC( b, bt );
  zVecAssignArray( &bvec, nn, zMatBuf(bt) ); /* bt is newly allocated, so that its rows are contiguous. */
  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ )
      for( k=0; k<n; k++ ){
        zMatElemNC(aw,n*i+k,n*k+j) += zMatElemNC(a,j,i);
        zMatElemNC(aw,n*k+i,n*j+k) += zMatElemNC(a,j,i);
      }
  if( !zLESolveGaussDST( aw, &bvec, x, idx, s ) ){
    ZRUNERROR( ZM_ERR_MAT_SINGULAR );
    ans = NULL;
  } else /* the rows of ans are aligned with its column capacity, which might be larger than n. */
    for( i=0; i<n; i++ )
      zRawVecCopy( zVecBufNC(x) + n*i, zMatRowBufNC(ans,i), n );
 TERMINATE:
  zMatFree( bt );
  zMatFree( aw );
  zIndexFree( idx );
  zVecFreeAtOnce( 2, s, x );
  return ans;
}

/* solve a small linear equation m x = b with partial pivoting, where m is an n x n matrix (n <= 4)
 * stored in a row-major array and is destroyed. It returns the false value if a pivot is not greater
 * than tol. */
static bool _zLyapunovSolveBSSmall(double m[16], double b[4], int n, double tol)
{
  int i, j, k, p;
  double v;

  for( k=0; k<n; k++ ){
    for( p=k, i=k+1; i<n; i++ )
      if( fabs( m[i*n+k] ) > fabs( m[p*n+k] ) ) p = i;
    if( !( fabs( m[p*n+k] ) > tol ) ) return false; /* negated to reject NaN */
    if( p != k ){
      for( j=k; j<n; j++ ){
        v = m[k*n+j]; m[k*n+j] = m[p*n+j]; m[p*n+j] = v;
      }
      v = b[k]; b[k] = b[p]; b[p] = v;
    }
    for( i=k+1; i<n; i++ ){
      v = m[i*n+k] / m[k*n+k];
      for( j=k+1; j<n; j++ ) m[i*n+j] -= v * m[k*n+j];
      b[i] -= v * b[k];
    }
  }
  for( k=n-1; k>=0; k-- ){
    for( j=k+1; j<n; j++ ) b[k] -= m[k*n+j] * b[j];
    b[k] /= m[k*n+k];
  }
  return true;
}

/* Lyapunov equation solver by Bartels-Stewart's method. */
zMat zLyapunovSolveBS(const zMat a, const zMat b, zMat ans)
{
  zMat r, u, f, w;
  int *head, n, nb, bi, bj, i0, i1, j0, j1, p, q, i, j, k, l;
  double m[16], y[4], v, tol;

  if( !zMatIsSqr(a) || !zMatIsSqr(b) || !zMatIsSqr(ans) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return NULL;
  }
  if( !zMatSizeEqual(a,ans) || !zMatSizeEqual(b,ans) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  n = zMatRowSizeNC(a);
  r = zMatAllocSqr( n );
  u = zMatAllocSqr( n );
  f = zMatAllocSqr( n );
  w = zMatAllocSqr( n );
  head = zAlloc( int, n + 1 );
  if( !r || !u || !f || !w || !head ){
    ans = NULL;
    goto TERMINATE;
  }
  /* real Schur decomposition A = U R U^T */
  if( !zMatDecompSchur( a, r, u, 0 ) ){
    ans = NULL;
    goto TERMINATE;
  }
  /* the transformed equation Y R + R^T Y = F, where Y = U^T X U and F = U^T B U */
  zMulMatTMatNC( u, b, w );
  zMulMatMatNC( w, u, f );
  /* the first rows of the diagonal blocks of R */
  for( nb=0, k=0; k<n; nb++ ){
    head[nb] = k;
    k += ( k < n-1 && zMatElemNC(r,k+1,k) != 0 ) ? 2 : 1;
  }
  head[nb] = n;
  tol = DBL_EPSILON * zMatNorm( r );
  /* Y_IJ R_JJ + R_II^T Y_IJ = F_IJ - sum_{K<J} Y_IK R_KJ - sum_{K<I} R_KI^T Y_KJ, which is
   * solved for the blocks in the order of the columns J and the rows I. Y overwrites F. */
  for( bj=0; bj<nb; bj++ ){
    j0 = head[bj]; j1 = head[bj+1]; q = j1 - j0;
    for( bi=0; bi<nb; bi++ ){
      i0 = head[bi]; i1 = head[bi+1]; p = i1 - i0;
      for( i=i0; i<i1; i++ )
        for( j=j0; j<j1; j++ ){
          v = zMatElemNC(f,i,j);
          for( k=0; k<j0; k++ ) v -= zMatElemNC(f,i,k) * zMatElemNC(r,k,j);
          for( k=0; k<i0; k++ ) v -= zMatElemNC(r,k,i) * zMatElemNC(f,k,j);
          y[(i-i0)*q+(j-j0)] = v;
        }
      /* coefficients of vec(Y_IJ) in the row-major order */
      for( k=0; k<p*q*p*q; k++ ) m[k] = 0;
      for( i=0; i<p; i++ )
        for( j=0; j<q; j++ )
          for( l=0; l<q; l++ ) m[(i*q+j)*p*q+(i*q+l)] += zMatElemNC(r,j0+l,j0+j); /* Y R_JJ */
      for( i=0; i<p; i++ )
        for( j=0; j<q; j++ )
          for( l=0; l<p; l++ ) m[(i*q+j)*p*q+(l*q+j)] += zMatElemNC(r,i0+l,i0+i); /* R_II^T Y */
      if( !_zLyapunovSolveBSSmall( m, y, p*q, tol ) ){
        ZRUNERROR( ZM_ERR_MAT_SINGULAR );
        ans = NULL;
        goto TERMINATE;
      }
      for( i=0; i<p; i++ )
        for( j=0; j<q; j++ ) zMatSetElemNC( f, i0+i, j0+j, y[i*q+j] );
    }
  }
  /* X = U Y U^T */
  zMulMatMatNC( u, f, w );
  zMulMatMatTNC( w, u, ans );

 TERMINATE:
  zMatFreeAtOnce( 4, r, u, f, w );
  zFree( head );
  return ans;
}

/* the default Lyapunov equation solver. */
zMat (* zLyapunovSolve)(const zMat a, const zMat b, zMat ans) = zLyapunovSolveBS;

/* ********************************************************** */
/* algebraic Riccati equation
 * ********************************************************** */

/* margin of the shift of Bass' method relative to the spectral radius of A */
#define ZM_RICCATI_BASS_MARGIN 0.1

/* check if the sizes of matrices of Riccati equation are consistent. */
static bool _zRiccatiCheckSize(const zMat a, const zMat g, const zMat q, const zMat p)
{
  if( !zMatIsSqr(a) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return false;
  }
  if( !zMatSizeEqual(a,g) || !zMatSizeEqual(a,q) || !zMatSizeEqual(a,p) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return false;
  }
  return true;
}

/* residual of Riccati equation A^T P + P A - P G P + Q at a symmetric matrix P, where w1 and w2
 * are workspaces. G P is left in w2. The magnitude of the terms ||Q||+2||P A||+||P G P||, to which
 * the round-off errors of the residual are proportional, is stored in scale unless it is the null
 * pointer. */
static double _zRiccatiResidual(const zMat a, const zMat g, const zMat q, const zMat p, zMat res, zMat w1, zMat w2, double *scale)
{
  int i, j;

  zMulMatMatNC( p, a, w1 );
  for( i=0; i<zMatRowSizeNC(res); i++ )
    for( j=0; j<zMatColSizeNC(res); j++ )
      zMatSetElemNC( res, i, j, zMatElemNC(w1,i,j) + zMatElemNC(w1,j,i) + zMatElemNC(q,i,j) );
  if( scale ) *scale = zMatNorm( q ) + 2 * zMatNorm( w1 );
  zMulMatMatNC( g, p, w2 );
  zMulMatMatNC( p, w2, w1 );
  zMatSubNCDRC( res, w1 );
  if( scale ) *scale += zMatNorm( w1 );
  return zMatNorm( res );
}

/* residual of Riccati equation. */
double zRiccatiResidual(const zMat a, const zMat g, const zMat q, const zMat p, zMat res)
{
  zMat r, w1, w2;
  double norm = HUGE_VAL;

  if( !_zRiccatiCheckSize( a, g, q, p ) ) return HUGE_VAL;
  if( res && !zMatSizeEqual( a, res ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return HUGE_VAL;
  }
  r = res ? res : zMatAllocSqr( zMatRowSizeNC(a) );
  w1 = zMatAllocSqr( zMatRowSizeNC(a) );
  w2 = zMatAllocSqr( zMatRowSizeNC(a) );
  if( r && w1 && w2 )
    norm = _zRiccatiResidual( a, g, q, p, r, w1, w2, NULL );
  if( !res ) zMatFree( r );
  zMatFreeAtOnce( 2, w1, w2 );
  return norm;
}

/* symmetrize a matrix to cancel round-off errors. */
static void _zRiccatiSymmetrize(zMat p)
{
  int i, j;
  double v;

  for( i=0; i<zMatRowSizeNC(p); i++ )
    for( j=i+1; j<zMatColSizeNC(p); j++ ){
      v = 0.5 * ( zMatElemNC(p,i,j) + zMatElemNC(p,j,i) );
      zMatSetElemNC( p, i, j, v );
      zMatSetElemNC( p, j, i, v );
    }
}

/* check the termination of Kleinman's iteration for Riccati equation by the residual err relative to
 * the magnitude of the terms scale, where err_old and err_older are the residuals at the previous two
 * steps.
 * The iteration converges quadratically if the stabilizing solution exists, while it converges only
 * linearly with the ratio of the residuals 1/4 if the solution is not stabilizing, where A - G P has
 * eigenvalues on the imaginary axis. Hence, it fails if the last two ratios of the residuals are
 * between ZM_RICCATI_RATIO_LINEAR_MIN and ZM_RICCATI_RATIO_LINEAR_MAX when the residual becomes
 * smaller than tol.
 * The iteration is regarded to stagnate at the limit of the accuracy if the residual stops decreasing
 * after it becomes relatively smaller than ZM_RICCATI_RESIDUAL_QUADRATIC, below which the iteration is
 * expected to converge quadratically, while the residual may increase at the early steps far from the
 * solution. If monotone is true, the residual is expected to decrease monotonically, and the iteration
 * is regarded to stagnate as soon as the residual stops decreasing.
 * It returns 1 if the residual becomes smaller than tol, -1 if the iteration fails, and 0 if the
 * iteration continues. */
#define ZM_RICCATI_RATIO_LINEAR_MIN   0.125
#define ZM_RICCATI_RATIO_LINEAR_MAX   0.5
#define ZM_RICCATI_RESIDUAL_QUADRATIC sqrt( DBL_EPSILON )
static bool _zRiccatiIsLinearRatio(double err, double err_old)
{
  return err > ZM_RICCATI_RATIO_LINEAR_MIN * err_old && err < ZM_RICCATI_RATIO_LINEAR_MAX * err_old;
}
static int _zRiccatiCheckTermination(double err, double err_old, double err_older, double scale, double tol, bool monotone)
{
  if( err < tol * scale ){
    if( _zRiccatiIsLinearRatio( err, err_old ) && _zRiccatiIsLinearRatio( err_old, err_older ) ){
      ZRUNERROR( ZM_ERR_RICCATI_NONSTABILIZING );
      return -1;
    }
    return 1;
  }
  if( !( err < HUGE_VAL ) ){ /* diverged, including the case of NaN */
    ZRUNERROR( ZM_ERR_RICCATI_DIVERGED );
    return -1;
  }
  if( err >= err_old && ( monotone || err < ZM_RICCATI_RESIDUAL_QUADRATIC * scale ) ){ /* stagnated */
    ZRUNERROR( ZM_ERR_RICCATI_STAGNATED, err );
    return -1;
  }
  return 0;
}

/* initial solution P that makes A - G P stable by Bass' method, where the solution X of Lyapunov
 * equation (A + beta I) X + X (A + beta I)^T = 2 G, which is positive-definite if all eigenvalues
 * of A + beta I have positive real parts and (A, G) is controllable, gives A - G X^-1 stable, since
 * (A - G X^-1) X + X (A - G X^-1)^T = -2 beta X. beta is chosen as small as possible, since a large
 * beta makes X close to singular and the initial solution X^-1 inaccurate. */
static zMat _zRiccatiInitBass(const zMat a, const zMat g, zMat p, zMat w1, zMat w2)
{
  zCVec eigval;
  double beta = 0, rho = 0;
  int i;

  if( !( eigval = zCVecAlloc( zMatRowSizeNC(a) ) ) ) return NULL;
  if( !zMatEig( a, eigval, NULL, 0 ) ){
    zCVecFree( eigval );
    return NULL;
  }
  for( i=0; i<zCVecSizeNC(eigval); i++ ){
    if( -zCVecElemNC(eigval,i)->re > beta ) beta = -zCVecElemNC(eigval,i)->re;
    if( zComplexAbs( zCVecElemNC(eigval,i) ) > rho ) rho = zComplexAbs( zCVecElemNC(eigval,i) );
  }
  zCVecFree( eigval );
  beta += rho > 0 ? ZM_RICCATI_BASS_MARGIN * rho : 1;
  zMatTNC( a, w1 );
  for( i=0; i<zMatRowSizeNC(a); i++ )
    zMatElemNC(w1,i,i) += beta;
  zMatMulNC( g, 2, p );
  if( !zLyapunovSolveBS( w1, p, w2 ) || !zMatInv( w2, p ) ){
    ZRUNERROR( ZM_ERR_RICCATI_UNCONTROLLABLE );
    return NULL;
  }
  _zRiccatiSymmetrize( p );
  return p;
}

/* Kleinman's (Newton's) iteration for Riccati equation from an initial solution P_0 that makes
 * A - G P_0 stable, which solves Lyapunov equations (A - G P_k)^T P_k+1 + P_k+1 (A - G P_k) + P_k G P_k + Q = 0.
 * Once the residual becomes relatively smaller than tol, the iteration is continued until the residual
 * stops decreasing, i.e., the solution reaches the limit of the accuracy, and the solution with the
 * smallest residual is returned. Hence, at least one step is taken even if P_0 already satisfies tol.
 * monotone has to be true if P_0 is so close to the solution that the residual is expected to decrease
 * monotonically (see _zRiccatiCheckTermination()). */
static zMat _zRiccatiUpdateKleinman(const zMat a, const zMat g, const zMat q, double tol, int iter, bool monotone, zMat p)
{
  zMat ak, qk, res, w1, w2, p_best;
  double err, err_old = HUGE_VAL, err_older = HUGE_VAL, err_best = HUGE_VAL, scale;
  int k;
  bool converged = false;

  ak = zMatAllocSqr( zMatRowSizeNC(a) );
  qk = zMatAllocSqr( zMatRowSizeNC(a) );
  res = zMatAllocSqr( zMatRowSizeNC(a) );
  w1 = zMatAllocSqr( zMatRowSizeNC(a) );
  w2 = zMatAllocSqr( zMatRowSizeNC(a) );
  p_best = zMatAllocSqr( zMatRowSizeNC(a) );
  if( !ak || !qk || !res || !w1 || !w2 || !p_best ){
    p = NULL;
    goto TERMINATE;
  }
  ZM_ITER_INIT( iter );
  for( k=0; ; k++ ){
    err = _zRiccatiResidual( a, g, q, p, res, w1, w2, &scale );
    if( converged ){
      if( !( err < err_best ) ) break; /* reached the limit of the accuracy */
    } else
    switch( _zRiccatiCheckTermination( err, err_old, err_older, scale, tol, monotone ) ){
     case 1: converged = true; break;
     case 0: break;
     default: p = NULL; goto TERMINATE;
    }
    if( err < err_best ){
      err_best = err;
      zMatCopyNC( p, p_best );
    }
    if( k >= iter ){
      if( converged ) break;
      ZM_ITER_WARN( iter );
      p = NULL;
      goto TERMINATE;
    }
    err_older = err_old;
    err_old = err;
    /* A_k = A - G P_k, Q_k = -( P_k G P_k + Q ) */
    zMulMatMatNC( g, p, w1 );
    zMatSubNC( a, w1, ak );
    zMulMatMatNC( p, w1, qk );
    zMatAddNCDRC( qk, q );
    zMatMulNCDRC( qk, -1 );
    if( !zLyapunovSolveBS( ak, qk, p ) ){
      if( converged ) break;
      p = NULL;
      goto TERMINATE;
    }
    _zRiccatiSymmetrize( p );
  }
  zMatCopyNC( p_best, p ); /* the solution with the smallest residual */
 TERMINATE:
  zMatFreeAtOnce( 6, ak, qk, res, w1, w2, p_best );
  return p;
}

/* solve Riccati equation by Kleinman's method. */
zMat zRiccatiSolveKleinman(const zMat a, const zMat g, const zMat q, double tol, int iter, zMat p)
{
  zMat w1, w2;

  if( !_zRiccatiCheckSize( a, g, q, p ) ) return NULL;
  if( tol == 0 ) tol = ZM_RICCATI_TOL_DEFAULT;
  w1 = zMatAllocSqr( zMatRowSizeNC(a) );
  w2 = zMatAllocSqr( zMatRowSizeNC(a) );
  if( !w1 || !w2 || !_zRiccatiInitBass( a, g, p, w1, w2 ) )
    p = NULL;
  zMatFreeAtOnce( 2, w1, w2 );
  return p ? _zRiccatiUpdateKleinman( a, g, q, tol, iter, false, p ) : NULL;
}

/* Hamiltonian matrix H = [ A -G/s; -s Q -A^T ] of Riccati equation balanced by s = sqrt(|G|/|Q|),
 * the stabilizing solution of which is s P. It returns s. */
static double _zRiccatiAPCreateHamiltonian(const zMat a, const zMat g, const zMat q, zMat h)
{
  double s;
  int n, i, j;

  n = zMatRowSizeNC(a);
  s = zMatNorm( g ) > 0 && zMatNorm( q ) > 0 ? sqrt( zMatNorm( g ) / zMatNorm( q ) ) : 1;
  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ ){
      zMatSetElemNC( h, i,   j,    zMatElemNC(a,i,j) );
      zMatSetElemNC( h, i,   j+n, -zMatElemNC(g,i,j) / s );
      zMatSetElemNC( h, i+n, j,   -zMatElemNC(q,i,j) * s );
      zMatSetElemNC( h, i+n, j+n, -zMatElemNC(a,j,i) );
    }
  return s;
}

/* a basis u of the stable invariant subspace of a Hamiltonian matrix h, which consists of the
 * eigenvectors associated with the stable eigenvalues, where a pair of complex conjugate
 * eigenvectors, the one with the positive imaginary part of which comes first, is replaced with the
 * real and imaginary parts of the first, which span the same subspace. It fails if an eigenvalue,
 * the real part of which is not greater than tol |H| in the absolute value, is regarded to be on the
 * imaginary axis, or the number of the stable eigenvalues is not a half of the size of h. */
static bool _zRiccatiAPStableSubspace(const zMat h, double tol, int iter, zMat u)
{
  zCVec eigval;
  zCMat eigbase;
  zComplex *z;
  double eps;
  int n, i, j, k;
  bool ret = false;

  n = zMatColSizeNC(u);
  eigval = zCVecAlloc( 2*n );
  eigbase = zCMatAllocSqr( 2*n );
  if( !eigval || !eigbase ) goto TERMINATE;
  eps = tol * zMatNorm( h );
  if( !zMatEigDQR( h, eigval, eigbase, iter ) ) goto TERMINATE;
  for( j=0, k=0; k<2*n; k++ ){
    if( fabs( zCVecElemNC(eigval,k)->re ) <= eps ){
      j = -1;
      break;
    }
    if( !( zCVecElemNC(eigval,k)->re < 0 ) ) continue;
    if( zCVecElemNC(eigval,k)->im < 0 ) continue; /* the conjugate of the previous one */
    if( j + ( zCVecElemNC(eigval,k)->im > 0 ? 2 : 1 ) > n ){
      j = -1;
      break;
    }
    for( i=0; i<2*n; i++ ){
      z = zCMatElemNC(eigbase,i,k);
      zMatSetElemNC( u, i, j, z->re );
      if( zCVecElemNC(eigval,k)->im > 0 ) zMatSetElemNC( u, i, j+1, z->im );
    }
    j += zCVecElemNC(eigval,k)->im > 0 ? 2 : 1;
  }
  if( !( ret = ( j == n ) ) ) ZRUNERROR( ZM_ERR_RICCATI_HAMILTONIAN );
 TERMINATE:
  zCVecFree( eigval );
  zCMatFree( eigbase );
  return ret;
}

/* orthonormalize a basis u of the stable invariant subspace, and divide it into the upper and lower
 * halves u1 and u2. It fails if the basis vectors are not linearly independent. */
static bool _zRiccatiAPOrthonormalizeSubspace(const zMat u, zMat u1, zMat u2)
{
  zMat uq, ur;
  zIndex index;
  int n, i, j;
  bool ret = false;

  n = zMatColSizeNC(u);
  uq = zMatAlloc( 2*n, n );
  ur = zMatAllocSqr( n );
  index = zIndexCreate( n );
  if( !uq || !ur || !index ) goto TERMINATE;
  if( zMatDecompQR( u, uq, ur, index ) < n ){
    ZRUNERROR( ZM_ERR_RICCATI_EIGVEC );
    goto TERMINATE;
  }
  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ ){
      zMatSetElemNC( u1, i, j, zMatElemNC(uq,i,  j) );
      zMatSetElemNC( u2, i, j, zMatElemNC(uq,i+n,j) );
    }
  ret = true;
 TERMINATE:
  zMatFreeAtOnce( 2, uq, ur );
  zIndexFree( index );
  return ret;
}

/* check if the upper half u1 of the orthonormal basis is nonsingular, namely, the stabilizing
 * solution exists. u1 is regarded to be singular if its smallest singular value is not greater than
 * tol, which is 1/sqrt(1+|s P|^2) for the 2-norm |s P| of the solution. */
static bool _zRiccatiAPCheckSubspace(const zMat u1, double tol)
{
  zMat svl, svr;
  zVec sv;
  int n;
  bool ret = false;

  n = zMatRowSizeNC(u1);
  svl = zMatAllocSqr( n );
  svr = zMatAllocSqr( n );
  sv = zVecAlloc( n );
  if( !svl || !svr || !sv || zMatSVD( u1, svl, sv, svr ) < 0 ) goto TERMINATE;
  if( !( ret = ( zVecElemNC(sv,n-1) > tol ) ) ) ZRUNERROR( ZM_ERR_RICCATI_UNSTABILIZABLE );
 TERMINATE:
  zMatFreeAtOnce( 2, svl, svr );
  zVecFree( sv );
  return ret;
}

/* the solution P = U2 U1^-1 / s of Riccati equation from the stable invariant subspace [ U1; U2 ]
 * of the Hamiltonian matrix balanced by s. */
static zMat _zRiccatiAPSubspaceToSolution(const zMat u1, const zMat u2, double s, zMat p)
{
  if( !zMulMatInvMat( u2, u1, p ) ) return NULL;
  zMatDivDRC( p, s );
  _zRiccatiSymmetrize( p );
  return p;
}

/* solve Riccati equation by Arimoto-Potter's method. */
zMat zRiccatiSolveAP(const zMat a, const zMat g, const zMat q, double tol, int iter, zMat p)
{
  zMat h, u, u1, u2;
  double s;
  int n;

  if( !_zRiccatiCheckSize( a, g, q, p ) ) return NULL;
  if( tol == 0 ) tol = ZM_RICCATI_TOL_DEFAULT;
  n = zMatRowSizeNC(a);
  h = zMatAllocSqr( 2*n );
  u = zMatAlloc( 2*n, n );
  u1 = zMatAllocSqr( n );
  u2 = zMatAllocSqr( n );
  if( !h || !u || !u1 || !u2 ){
    p = NULL;
    goto TERMINATE;
  }
  s = _zRiccatiAPCreateHamiltonian( a, g, q, h );
  if( !_zRiccatiAPStableSubspace( h, tol, iter, u ) ||
      !_zRiccatiAPOrthonormalizeSubspace( u, u1, u2 ) ||
      !_zRiccatiAPCheckSubspace( u1, tol ) ||
      !_zRiccatiAPSubspaceToSolution( u1, u2, s, p ) ){
    p = NULL;
    goto TERMINATE;
  }
  /* refinement by Kleinman's iteration */
  p = _zRiccatiUpdateKleinman( a, g, q, tol, iter, true, p );
 TERMINATE:
  zMatFreeAtOnce( 4, h, u, u1, u2 );
  return p;
}

/* the default algebraic Riccati equation solver. */
zMat (* zRiccatiSolve)(const zMat a, const zMat g, const zMat q, double tol, int iter, zMat p) = zRiccatiSolveAP;
