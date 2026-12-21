/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_pex - polynomial expression class.
 */

#include <zm/zm_pex.h>

/* ********************************************************** */
/* CLASS: zPex
 * polynomial expression class
 * ********************************************************** */

/* regulate a polynomial. The zero polynomial is regulated to the one of dimension zero. */
zPex zPexRegulate(zPex p)
{
  int dim;

  for( dim=zPexDim(p); dim>0 && zPexCoeff(p,dim)==0; dim-- );
  zPexSetDim( p, dim );
  return p;
}

/* check if two polynomials are equal, where the coefficients of the higher dimensions are zero. */
bool zPexEqual(const zPex p1, const zPex p2, double tol)
{
  int i;

  for( i=0; i<=zMax(zPexDim(p1),zPexDim(p2)); i++ )
    if( !zEqual( i <= zPexDim(p1) ? zPexCoeff(p1,i) : 0, i <= zPexDim(p2) ? zPexCoeff(p2,i) : 0, tol ) ) return false;
  return true;
}

/* check if two polynomials exactly match, where the coefficients of the higher dimensions are zero. */
bool zPexMatch(const zPex p1, const zPex p2)
{
  int i;

  for( i=0; i<=zMax(zPexDim(p1),zPexDim(p2)); i++ )
    if( ( i <= zPexDim(p1) ? zPexCoeff(p1,i) : 0 ) != ( i <= zPexDim(p2) ? zPexCoeff(p2,i) : 0 ) ) return false;
  return true;
}

/* add a polynomial expression directly to another. */
zPex zPexAddDRC(zPex p1, const zPex p2)
{
  int i, dim;

  if( ( dim = zPexDim(p2) ) < 0 ){
    ZRUNERROR( ZM_ERR_PEX_INVALID_DIM );
    return NULL;
  }
  if( zPexDim(p1) < dim ){
    ZRUNERROR( ZM_ERR_PEX_DIMMISMATCH );
    return NULL;
  }
  for( i=0; i<=dim; i++ )
    zPexCoeff(p1,i) += zPexCoeff(p2,i);
  return p1;
}

/* subtract a polynomial expression directly from another. */
zPex zPexSubDRC(zPex p1, const zPex p2)
{
  int i, dim;

  if( ( dim = zPexDim(p2) ) < 0 ){
    ZRUNERROR( ZM_ERR_PEX_INVALID_DIM );
    return NULL;
  }
  if( zPexDim(p1) < dim ){
    ZRUNERROR( ZM_ERR_PEX_DIMMISMATCH );
    return NULL;
  }
  for( i=0; i<=dim; i++ )
    zPexCoeff(p1,i) -= zPexCoeff(p2,i);
  return p1;
}

/* add two polynomial expressions. */
zPex zPexAdd(const zPex p1, const zPex p2)
{
  zPex p;

  if( !( p = zPexAlloc( zMax( zPexDim(p1), zPexDim(p2) ) ) ) ) return NULL;
  zPexAddDRC( p, p1 );
  zPexAddDRC( p, p2 );
  zPexRegulate( p );
  return p;
}

/* substract a polynomial expression from another. */
zPex zPexSub(const zPex p1, const zPex p2)
{
  zPex p;

  if( !( p = zPexAlloc( zMax( zPexDim(p1), zPexDim(p2) ) ) ) ) return NULL;
  zPexAddDRC( p, p1 );
  zPexSubDRC( p, p2 );
  zPexRegulate( p );
  return p;
}

/* multiply a polynomial expression by another. */
zPex zPexMul(const zPex p1, const zPex p2)
{
  int i, j, dim1, dim2;
  zPex p;

  dim1 = zPexDim( p1 );
  dim2 = zPexDim( p2 );
  if( !( p = zPexAlloc( dim1 + dim2 ) ) ) return NULL;
  for( i=0; i<=dim2; i++ )
    for( j=0; j<=dim1; j++ )
      zPexCoeff(p,i+j) += zPexCoeff(p2,i)*zPexCoeff(p1,j);
  zPexRegulate( p );
  return p;
}

/* divide a polynomial expression directly by another, the dimension and the leading coefficient
 * of which are m and non-zero, respectively. The quotient is put into q, and p is replaced with
 * the remainder, the dimension of which is not reduced. */
static void _zPexDivDRC(zPex p, const zPex f, int m, zPex q)
{
  int i, k;
  double a;

  for( k=zPexDim(p)-m; k>=0; k-- ){
    a = zPexCoeff(p,k+m) / zPexCoeff(f,m);
    zPexSetCoeff( q, k, a );
    for( i=0; i<m; i++ )
      zPexCoeff(p,k+i) -= a * zPexCoeff(f,i);
    zPexSetCoeff( p, k+m, 0 );
  }
}

/* divide a polynomial expression by another. */
bool zPexDiv(const zPex p, const zPex f, zPex *q, zPex *r)
{
  int m;

  *q = *r = NULL;
  for( m=zPexDim(f); m>0 && zPexCoeff(f,m)==0; m-- );
  if( m < 0 || zPexCoeff(f,m) == 0 ){
    ZRUNERROR( ZM_ERR_ZERODIV );
    return false;
  }
  if( !( *r = zPexClone( p ) ) ) return false;
  if( !( *q = zPexAlloc( zMax( zPexDim(p)-m, 0 ) ) ) ){
    zPexFree( *r );
    *r = NULL;
    return false;
  }
  if( zPexDim(p) >= m ){
    _zPexDivDRC( *r, f, m, *q );
    zPexSetDim( *r, zMax( m-1, 0 ) );
  }
  zPexRegulate( *q );
  zPexRegulate( *r );
  return true;
}

/* expand factors into polynomial expression.
 * (internal function to modify \a factor) */
static zPex _zPexExpand(zVec factor)
{
  zPex p1, p2, p = NULL;
  int size, hsize;

  size = zVecSizeNC( factor );
  if( size == 1 ){
    if( !( p = zPexAlloc( 1 ) ) ) return NULL;
    zPexSetCoeff( p, 0,-zVecElemNC(factor,0) );
    zPexSetCoeff( p, 1, 1 );
    return p;
  }
  hsize = size / 2;
  zVecSetSizeNC( factor, hsize );
  p1 = _zPexExpand( factor );
  zVecSetSizeNC( factor, size-hsize );
  memmove( zVecBufNC(factor), zVecBufNC(factor)+hsize, sizeof(double)*zVecSizeNC(factor) ); /* overlapped if size is odd */
  p2 = _zPexExpand( factor );
  if( !p1 || !p2 ) goto TERMINATE;
  p = zPexMul( p1, p2 );

 TERMINATE:
  zPexFree( p1 );
  zPexFree( p2 );
  return p;
}

/* expand factors into a polynomial expression. */
zPex zPexExpand(const zVec factor)
{
  zVec f;
  zPex result;

  if( !( f = zVecClone( factor ) ) ) return NULL;
  result = _zPexExpand( f );
  zVecFree( f );
  return result;
}

/* expand imaginary factors into polynomial expression.
 * conjugate complex numbers are supposed to be paired as adjacencies.
 */
static zPex _zPexExpandIm(zCVec ifactor)
{
  zPex p1, p2, p = NULL;
  int size, hsize, hhsize;

  hsize = ( size = zVecSizeNC( ifactor ) ) / 2;
  if( hsize == 1 ){
    if( !( p = zPexAlloc( 2 ) ) ) return NULL;
    zPexSetCoeff( p, 0, zComplexSqrAbs(zCVecElemNC(ifactor,0)) );
    zPexSetCoeff( p, 1,-2*zCVecElemNC(ifactor,0)->re );
    zPexSetCoeff( p, 2, 1 );
    return p;
  }
  hhsize = hsize / 2;
  zVecSetSizeNC( ifactor, ( hsize = hhsize * 2 ) );
  p1 = _zPexExpandIm( ifactor );
  zVecSetSizeNC( ifactor, size-hsize );
  memmove( (void *)zCVecBufNC(ifactor), (const void *)( zCVecBufNC(ifactor)+hsize ), sizeof(zComplex)*zCVecSizeNC(ifactor) ); /* overlapped if size-hsize > hsize */
  p2 = _zPexExpandIm( ifactor );
  if( !p1 || !p2 ) goto TERMINATE;
  p = zPexMul( p1, p2 );

 TERMINATE:
  zPexFree( p1 );
  zPexFree( p2 );
  return p;
}

/* expand complex factors into a polynomial expression. */
zPex zPexCExpand(const zCVec factor)
{
  zVec rfactor;
  zCVec ifactor;
  zPex pr, pc, p = NULL;

  if( !zCVecToReImVec( factor, &rfactor, &ifactor, zTOL ) ) return NULL;
  pr = rfactor ? _zPexExpand( rfactor ) : NULL;
  pc = ifactor ? _zPexExpandIm( ifactor ) : NULL;
  if( ( rfactor && !pr ) || ( ifactor && !pc ) )
    p = NULL;
  else if( pr && pc )
    p = zPexMul( pr, pc );
  else if( pr )
    p = zPexClone( pr );
  else
    p = zPexClone( pc );
  zPexFree( pr );
  zPexFree( pc );
  zVecFree( rfactor );
  zCVecFree( ifactor );
  return p;
}

/* modulo of a primary expression. */
zPex zPexModulo(const zPex p1, double a, zPex p2)
{
  int i, j;

  if( !zPexCopy( p1, p2 ) ){
    ZRUNERROR( ZM_ERR_PEX_DIMMISMATCH );
    return NULL;
  }
  for( i=zPexDim(p2)-1; i>=0; i-- )
    for( j=i; j<zPexDim(p2); j++ )
      zPexCoeff(p2,j) -= a * zPexCoeff(p2,j+1);
  return p2;
}

/* differentiate a polynomial expression. */
zPex zPexDiff(const zPex p)
{
  int i, dim;
  zPex q;

  if( ( dim = zPexDim(p) - 1 ) < 0 ) return zPexAlloc( 0 ); /* zero polynomial */
  if( !( q = zPexAlloc( dim ) ) ) return NULL;
  for( i=0; i<=dim; i++ )
    zPexSetCoeff( q, i, zPexCoeff(p,i+1)*(i+1) );
  return q;
}

/* integrate a polynomial expression. */
zPex zPexIntg(const zPex p)
{
  int i, dim;
  zPex q;

  if( !( q = zPexAlloc( ( dim=zPexDim(p) ) + 1 ) ) ) return NULL;
  for( i=0; i<=dim; i++ )
    zPexSetCoeff( q, i+1, zPexCoeff(p,i)/(i+1) );
  return q;
}

/* evaluate a polynomial expression given an argument. */
double zPexVal(const zPex p, double arg)
{
  int i;
  double val;

  if( arg == 0 ) return zPexCoeff( p, 0 );
  for( val=zPexCoeff(p,zPexDim(p)), i=zPexDim(p)-1; i>=0; i-- )
    val = val * arg + zPexCoeff(p,i);
  return val;
}

/* evaluate a polynomial expression given a complex number argument. */
zComplex *zPexCVal(const zPex p, const zComplex *arg, zComplex *c)
{
  int i;
  zComplex tmp;

  i = zPexDim(p);
  zComplexCreate( c, zPexCoeff(p,i), 0 );
  for( ; i>0; i-- ){
    zComplexCMul( c, arg, &tmp );
    zComplexCreate( c, zPexCoeff(p,i-1)+tmp.re, tmp.im );
  }
  return c;
}

/* evaluate the differential value of a polynomial expression. */
double zPexDiffVal(const zPex p, int dim, double arg)
{
  int i;
  double c, result;

  i = zPexDim( p );
  c = zPermutation( i, dim );
  result = c * zPexCoeff( p, i );
  for( ; i>dim; i-- ){
    c *= (double)( i - dim ) / i;
    result = c * zPexCoeff( p, i-1 ) + result * arg;
  }
  return result;
}

/* scan a polynomial expression from a ZTK processor. */
zPex zPexFromZTK(ZTK *ztk)
{
  int i, dim;
  zPex p;

  if( !( p = zPexAlloc( ( dim = ZTKInt(ztk) ) ) ) ) return NULL;
  for( i=0; i<=dim; i++ )
    zPexSetCoeff( p, i, ZTKDouble(ztk) );
  return p;
}

/* scan a polynomial expression from a file. */
zPex zPexFScan(FILE *fp)
{
  int i, dim;
  zPex p;

  if( !zFInt( fp, &dim ) ){
    ZRUNERROR( ZM_ERR_PEX_DIMNOTFOUND );
    return NULL;
  }
  if( !( p = zPexAlloc( dim ) ) ) return NULL;
  for( i=0; i<=dim; i++ )
    if( !zFDouble( fp, &zPexCoeff(p,i) ) ){
      ZRUNWARN( ZM_WARN_PEX_SIZEMISMATCH, i, dim+1 );
      break;
    }
  return p;
}

/* print a polynomial expression to a file. */
void zPexFPrint(FILE *fp, const zPex p)
{
  int i;

  if( !p ) return;
  fprintf( fp, "%d (", zPexDim(p) );
  for( i=0; i<=zPexDim(p); i++ )
    fprintf( fp, " %.10g", zPexCoeff(p,i) );
  fprintf( fp, " )\n" );
}

#define __strcat_dec(str,buf,len,size) do{\
  if( ( len = strlen( buf ) ) < size ){\
    strcat( str, buf );\
    size -= len;\
  }\
} while(0)

/* express a polynomial expression to a string. */
char *zPexExprSPrint(char *str, int size, const zPex p, char c)
{
  int i, dim, len;
  char buf[BUFSIZ];
  double coeff;

  if( ( dim = zPexDim(p) ) < 0 )
    sprintf( str, "0" );
  else{
    str[0] = '\0';
    for( i=dim; i>=0; i-- ){
      if( i < dim && zPexCoeff(p,i) > 0 )
        __strcat_dec( str, " + ", len, size );
      else if( zPexCoeff(p,i) < 0 )
        __strcat_dec( str, " - ", len, size );
      if( zPexCoeff(p,i) != 0 ){
        coeff = fabs( zPexCoeff(p,i) );
        if( i == 0 || !zEqual( coeff, 1.0, zTOL ) ){
          sprintf( buf, "%.10g ", coeff );
          __strcat_dec( str, buf, len, size );
        }
        if( i > 0 ){
          sprintf( buf, "%c", c );
          __strcat_dec( str, buf, len, size );
        }
        if( i > 1 ){
          sprintf( buf, "^%d", i );
          __strcat_dec( str, buf, len, size );
        }
      }
    }
    if( str[0] == '\0' ) sprintf( str, "0" ); /* zero polynomial */
  }
  return str;
}

/* express a polynomial expression to the current position of a file. */
int zPexExprFPrint(FILE *fp, const zPex p, char c)
{
  char buf[BUFSIZ];

  zPexExprSPrint( buf, BUFSIZ, p, c );
  return fprintf( fp, "%s\n", buf );
}
