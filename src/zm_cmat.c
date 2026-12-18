/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_cmat - complex matrix class.
 */

#include <zm/zm_cmat.h>

/* allocate a complex matrix. */
zCMat zCMatAlloc(int rowsize, int colsize)
{
  zCMat m;

  if( !( m = zAlloc( zCMatStruct, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zArray2Alloc( m, zComplex, rowsize, colsize );
  if( !zCMatBufNC(m) ){
    zFree( m );
    return NULL;
  }
  return m;
}

/* free a complex matrix. */
void zCMatFree(zCMat m)
{
  if( m ){
    zArray2Free( m ); /* a borrowed buffer is not freed */
    free( m );
  }
}

/* zero a complex matrix. */
zCMat zCMatZero(zCMat m)
{
  int i, j;
  zComplex *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexZero( &r[j] );
  return m;
}

/* touchup a complex matrix. */
zCMat zCMatTouchup(zCMat m, double tol)
{
  int i, j;
  zComplex *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexTouchup( &r[j], tol );
  return m;
}

/* create a random complex matrix with a uniform range. */
zCMat zCMatRandUniform(zCMat m, double rmin, double imin, double rmax, double imax)
{
  int i, j;
  zComplex *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexCreate( &r[j], zRandF(rmin,rmax), zRandF(imin,imax) );
  return m;
}

/* create a complex random matrix with range matrices. */
zCMat zCMatRand(zCMat m, zCMat min, zCMat max)
{
  int i, j;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( j=0; j<zCMatColSizeNC(m); j++ )
      zComplexCreate( zCMatElemNC(m,i,j),
        zRandF(zCMatElemNC(min,i,j)->re,zCMatElemNC(max,i,j)->re),
        zRandF(zCMatElemNC(min,i,j)->im,zCMatElemNC(max,i,j)->im) );
  return m;
}

/* copy a complex matrix to another without checking size consistency. */
zCMat zCMatCopyNC(const zCMat src, zCMat dest)
{
  int i, j;
  zComplex *r1, *r;

  for( i=0; i<zCMatRowSizeNC(dest); i++ )
    for( r1=zCMatRowBufNC(src,i), r=zCMatRowBufNC(dest,i), j=0; j<zCMatColSizeNC(dest); j++ )
      zComplexCopy( &r1[j], &r[j] );
  return dest;
}

/* copy a complex matrix. */
zCMat zCMatCopy(const zCMat src, zCMat dest)
{
  if( !zCMatSizeEqual( src, dest ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatCopyNC( src, dest );
}

/* clone a complex matrix. */
zCMat zCMatClone(const zCMat src)
{
  zCMat dest;

  if( !src ) return NULL;
  if( ( dest = zCMatAlloc( zCMatRowSizeNC(src), zCMatColSizeNC(src) ) ) )
    zCMatCopyNC( src, dest );
  return dest;
}

/* convert a real matrix to a complex matrix. */
zCMat zMatToCMat(const zMat m, zCMat cm)
{
  int i, j;
  double *rm;
  zComplex *r;

  for( i=0; i<zCMatRowSizeNC(cm); i++ )
    for( rm=zMatRowBufNC(m,i), r=zCMatRowBufNC(cm,i), j=0; j<zCMatColSizeNC(cm); j++ )
      zComplexCreate( &r[j], rm[j], 0 );
  return cm;
}

/* abstract row vector of a complex matrix without checking size consistency. */
zCVec zCMatGetRowNC(const zCMat m, int row, zCVec v)
{
  memcpy( (void *)zCVecBufNC(v), (const void *)zCMatRowBufNC(m,row), sizeof(zComplex)*zCMatColSizeNC(m) );
  return v;
}

/* abstract column vector of a complex matrix without checking size consistency. */
zCVec zCMatGetColNC(const zCMat m, int col, zCVec v)
{
  int i;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    zComplexCopy( zCMatElemNC(m,i,col), zCVecElemNC(v,i) );
  return v;
}

/* abstract row vector of a complex matrix. */
zCVec zCMatGetRow(const zCMat m, int row, zCVec v)
{
  if( !zCMatColCVecSizeEqual( m, v ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  if( row >= zCMatRowSizeNC(m) ){
    ZRUNERROR( ZM_ERR_INVALID_ROW );
    return NULL;
  }
  return zCMatGetRowNC( m, row, v );
}

/* abstract column vector of a complex matrix. */
zCVec zCMatGetCol(const zCMat m, int col, zCVec v)
{
  if( !zCMatRowCVecSizeEqual( m, v ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  if( col >= zCMatColSizeNC(m) ){
    ZRUNERROR( ZM_ERR_INVALID_COL );
    return NULL;
  }
  return zCMatGetColNC( m, col, v );
}

/* put a row vector to a complex matrix without checking size consistency. */
zCMat zCMatPutRowNC(zCMat m, int row, const zCVec v)
{
  memcpy( (void *)zCMatRowBufNC(m,row), (const void *)zCVecBufNC(v), sizeof(zComplex)*zCVecSizeNC(v) );
  return m;
}

/* put a column vector to a complex matrix without checking size consistency. */
zCMat zCMatPutColNC(zCMat m, int col, const zCVec v)
{
  int i;

  for( i=0; i<zCVecSizeNC(v); i++ )
    zComplexCopy( zCVecElemNC(v,i), zCMatElemNC(m,i,col) );
  return m;
}

/* put a row vector to a complex matrix. */
zCMat zCMatPutRow(zCMat m, int row, const zCVec v)
{
  if( !zCMatColCVecSizeEqual( m, v ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  if( row >= zCMatRowSizeNC(m) ){
    ZRUNERROR( ZM_ERR_INVALID_ROW );
    return NULL;
  }
  return zCMatPutRowNC( m, row, v );
}

/* put a column vector to a complex matrix. */
zCMat zCMatPutCol(zCMat m, int col, const zCVec v)
{
  if( !zCMatRowCVecSizeEqual( m, v ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  if( col >= zCMatColSizeNC(m) ){
    ZRUNERROR( ZM_ERR_INVALID_COL );
    return NULL;
  }
  return zCMatPutColNC( m, col, v );
}

/* check if two complex matrices exactly match with each other. */
bool zCMatMatch(const zCMat m1, const zCMat m2)
{
  int i, j;
  zComplex *r1, *r2;

  if( !zCMatSizeEqual( m1, m2 ) ) return false;
  for( i=0; i<zCMatRowSizeNC(m1); i++ )
    for( r1=zCMatRowBufNC(m1,i), r2=zCMatRowBufNC(m2,i), j=0; j<zCMatColSizeNC(m1); j++ )
      if( !zComplexMatch( &r1[j], &r2[j] ) ) return false;
  return true;
}

/* check if two complex matrices are equal. */
bool zCMatEqual(const zCMat m1, const zCMat m2, double tol)
{
  int i, j;
  zComplex *r1, *r2;

  if( !zCMatSizeEqual( m1, m2 ) ) return false;
  for( i=0; i<zCMatRowSizeNC(m1); i++ )
    for( r1=zCMatRowBufNC(m1,i), r2=zCMatRowBufNC(m2,i), j=0; j<zCMatColSizeNC(m1); j++ )
      if( !zComplexEqual( &r1[j], &r2[j], tol ) ) return false;
  return true;
}

/* check if a complex matrix is tiny. */
bool zCMatIsTol(const zCMat m, double tol)
{
  int i, j;
  zComplex *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      if( !zComplexIsTol( &r[j], tol ) ) return false;
  return true;
}

/* add two complex matrices without checking size consistency. */
zCMat zCMatAddNC(const zCMat m1, const zCMat m2, zCMat m)
{
  int i, j;
  zComplex *r1, *r2, *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r1=zCMatRowBufNC(m1,i), r2=zCMatRowBufNC(m2,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexAdd( &r1[j], &r2[j], &r[j] );
  return m;
}

/* subtract a complex matrix from another without checking size consistency. */
zCMat zCMatSubNC(const zCMat m1, const zCMat m2, zCMat m)
{
  int i, j;
  zComplex *r1, *r2, *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r1=zCMatRowBufNC(m1,i), r2=zCMatRowBufNC(m2,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexSub( &r1[j], &r2[j], &r[j] );
  return m;
}

/* reverse a complex matrix without checking size consistency. */
zCMat zCMatRevNC(const zCMat m1, zCMat m)
{
  int i, j;
  zComplex *r1, *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r1=zCMatRowBufNC(m1,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexRev( &r1[j], &r[j] );
  return m;
}

/* multiply a complex matrix by a real scalar value without checking size consistency. */
zCMat zCMatMulNC(const zCMat m1, double k, zCMat m)
{
  int i, j;
  zComplex *r1, *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r1=zCMatRowBufNC(m1,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexMul( &r1[j], k, &r[j] );
  return m;
}

/* divide a complex matrix by a real scalar value without checking size consistency. */
zCMat zCMatDivNC(const zCMat m1, double k, zCMat m)
{
  int i, j;
  zComplex *r1, *r;
  double ki = 1.0 / k;

  if( _zIsNormalDouble( ki ) ){ /* see zRawVecDiv() */
    for( i=0; i<zCMatRowSizeNC(m); i++ )
      for( r1=zCMatRowBufNC(m1,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
        _zComplexMul( &r1[j], ki, &r[j] );
  } else{
    for( i=0; i<zCMatRowSizeNC(m); i++ )
      for( r1=zCMatRowBufNC(m1,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
        _zComplexDiv( &r1[j], k, &r[j] );
  }
  return m;
}

/* multiply a complex matrix by a complex scalar without checking size consistency. */
zCMat zCMatCMulNC(const zCMat m1, const zComplex *z, zCMat m)
{
  int i, j;
  zComplex *r1, *r;

  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r1=zCMatRowBufNC(m1,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexCMul( &r1[j], z, &r[j] );
  return m;
}

/* divide a complex matrix by a complex scalar without checking size consistency. */
zCMat zCMatCDivNC(const zCMat m1, const zComplex *z, zCMat m)
{
  int i, j;
  zComplex *r1, *r;

  if( z->re == 0 && z->im == 0 ){
    ZRUNERROR( ZM_ERR_ZERODIV );
    return NULL;
  }
  for( i=0; i<zCMatRowSizeNC(m); i++ )
    for( r1=zCMatRowBufNC(m1,i), r=zCMatRowBufNC(m,i), j=0; j<zCMatColSizeNC(m); j++ )
      zComplexCDiv( &r1[j], z, &r[j] );
  return m;
}

/* add two complex matrices. */
zCMat zCMatAdd(const zCMat m1, const zCMat m2, zCMat m)
{
  if( !zCMatSizeEqual(m1,m2) || !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatAddNC( m1, m2, m );
}

/* substract a complex matrix from another. */
zCMat zCMatSub(const zCMat m1, const zCMat m2, zCMat m)
{
  if( !zCMatSizeEqual(m1,m2) || !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatSubNC( m1, m2, m );
}

/* reverse a complex matrix. */
zCMat zCMatRev(const zCMat m1, zCMat m)
{
  if( !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatRevNC( m1, m );
}

/* multiply a complex matrix by a real scalar value. */
zCMat zCMatMul(const zCMat m1, double k, zCMat m)
{
  if( !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatMulNC( m1, k, m );
}

/* divide a complex matrix by a real scalar value. */
zCMat zCMatDiv(const zCMat m1, double k, zCMat m)
{
  if( !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  if( k == 0 ){
    ZRUNERROR( ZM_ERR_ZERODIV );
    return NULL;
  }
  return zCMatDivNC( m1, k, m );
}

/* multiply a complex matrix by a complex number. */
zCMat zCMatCMul(const zCMat m1, const zComplex *z, zCMat m)
{
  if( !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatCMulNC( m1, z, m );
}

/* divide a complex matrix by a complex number. */
zCMat zCMatCDiv(const zCMat m1, const zComplex *z, zCMat m)
{
  if( !zCMatSizeEqual(m1,m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMatCDivNC( m1, z, m );
}

/* multiply a complex matrix and a complex column vector without checking size consistency. */
zCVec zCMulMatVecNC(const zCMat m, const zCVec v1, zCVec v)
{
  int i, j;
  zComplex *e, z;

  for( i=0; i<zCMatRowSizeNC(m); i++ ){
    e = zCMatRowBufNC(m,i);
    zComplexZero( zCVecElemNC(v,i) );
    for( j=0; j<zCMatColSizeNC(m); j++ ){
      zComplexCMul( &e[j], zCVecElemNC(v1,j), &z );
      zComplexAdd( zCVecElemNC(v,i), &z, zCVecElemNC(v,i) );
    }
  }
  return v;
}

/* multiply a complex matrix and a complex column vector. */
zCVec zCMulMatVec(const zCMat m, const zCVec v1, zCVec v)
{
  if( !zCMatColCVecSizeEqual(m,v1) || !zCMatRowCVecSizeEqual(m,v) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return NULL;
  }
  return zCMulMatVecNC( m, v1, v );
}

/* multiply two complex matrices without checking the size consistency. */
zCMat zCMulMatMatNC(const zCMat m1, const zCMat m2, zCMat m)
{
  int i, j, k;
  zComplex *e1, *e, z;

  for( i=0; i<zCMatRowSizeNC(m1); i++ ){
    e1 = zCMatRowBufNC(m1,i);
    e = zCMatRowBufNC(m,i);
    for( j=0; j<zCMatColSizeNC(m2); j++ ){
      zComplexZero( &e[j] );
      for( k=0; k<zCMatColSizeNC(m1); k++ ){
        zComplexCMul( &e1[k], zCMatElemNC(m2,k,j), &z );
        zComplexAdd( &e[j], &z, &e[j] );
      }
    }
  }
  return m;
}

/* multiply two complex matrices. */
zCMat zCMulMatMat(const zCMat m1, const zCMat m2, zCMat m)
{
  if( zCMatColSizeNC(m1) != zCMatRowSizeNC(m2) ||
      !zCMatRowSizeEqual( m1, m ) || zCMatColSizeNC(m2) != zCMatColSizeNC(m) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zCMulMatMatNC( m1, m2, m );
}

/* print a complex matrix out to a file. */
void zCMatFPrint(FILE *fp, const zCMat m)
{
  int i, j;

  if( !m )
    fprintf( fp, "(null matrix)\n" );
  else{
    fprintf( fp,"(%d, %d) {\n",
      zCMatRowSizeNC(m), zCMatColSizeNC(m) );
    for( i=0; i<zCMatRowSizeNC(m); i++ ){
      for( j=0; j<zCMatColSizeNC(m); j++ ){
        zComplexFPrint( fp, zCMatElemNC(m,i,j) );
        fprintf( fp, ", " );
      }
      fprintf( fp, "\n" );
    }
    fprintf( fp, "}\n" );
  }
}
