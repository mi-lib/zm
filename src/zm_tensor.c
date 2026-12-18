/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_tensor - tensor of an arbitrary rank.
 */

#include <zm/zm_tensor.h>
#include <stdarg.h>

/* ********************************************************** */
/* tensor
 * ********************************************************** */

/* allocate a tensor with capacities. */
zTensor zTensorAllocCapacity(int rank, const int size[], const int capacity[])
{
  zTensor t;

  if( !( t = zAlloc( zTensorStruct, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( !zArrayNAllocCapacity( t, rank, size, capacity ) ){
    free( t );
    return NULL;
  }
  return t;
}

/* allocate a tensor. */
zTensor zTensorAlloc(int rank, const int size[])
{
  return zTensorAllocCapacity( rank, size, NULL );
}

/* allocate a tensor of sizes given by variable arguments. */
zTensor zTensorAllocList(int rank, ...)
{
  zTensor t;
  int *size, i;
  va_list args;

  if( rank < 0 ){
    ZRUNERROR( ZEDA_ERR_ARRAYN_INVALID_RANK, rank );
    return NULL;
  }
  if( rank == 0 ) return zTensorAlloc( 0, NULL );
  if( !( size = zAlloc( int, rank ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  va_start( args, rank );
  for( i=0; i<rank; i++ ) size[i] = va_arg( args, int );
  va_end( args );
  t = zTensorAlloc( rank, size );
  zFree( size );
  return t;
}

/* free a tensor. */
void zTensorFree(zTensor t)
{
  if( !t ) return;
  zTensorDestroy( t ); /* a borrowed buffer is not freed */
  free( t );
}

/* make a tensor borrow a buffer. */
zTensor zTensorAssign(zTensor t, int rank, const int size[], const int stride[], double *buf)
{
  return zArrayNAssign( t, rank, size, stride, buf ) ? t : NULL;
}

/* make a tensor borrow a contiguous buffer. */
zTensor zTensorAssignContiguous(zTensor t, int rank, const int size[], double *buf)
{
  return zArrayNAssignContiguous( t, rank, size, buf ) ? t : NULL;
}

/* make a tensor borrow a sub-tensor at a position along an axis. */
zTensor zTensorSelect(const zTensorStruct *src, int axis, int pos, zTensor view)
{
  return zArrayNSelect( src, axis, pos, view ) ? view : NULL;
}

/* make a tensor borrow a range of sub-tensors along an axis. */
zTensor zTensorSlice(const zTensorStruct *src, int axis, int start, int len, zTensor view)
{
  return zArrayNSlice( src, axis, start, len, view ) ? view : NULL;
}

/* view a tensor of rank 1 as a vector. */
zVec zTensorToVec(const zTensorStruct *t, zVec v)
{
  if( t->rank != 1 || ( t->size[0] > 1 && t->stride[0] != 1 ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SIZE_MISMATCH );
    return NULL;
  }
  zVecAssignArray( v, t->size[0], t->buf );
  return v;
}

/* view a tensor of rank 2 as a matrix. */
zMat zTensorToMat(const zTensorStruct *t, zMat m)
{
  if( t->rank != 2 || ( t->size[1] > 1 && t->stride[1] != 1 ) ||
      ( t->size[0] > 1 && t->stride[0] < t->size[1] ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SIZE_MISMATCH );
    return NULL;
  }
  zMatAssignArray( m, t->size[0], t->size[1], t->buf );
  zMatRowCapacity(m) = t->size[0];
  zMatColCapacity(m) = t->size[0] > 1 ? t->stride[0] : t->size[1];
  return m;
}

/* element-wise operations */

/* (Element-wise operations scan a tensor row by row by zArrayNRows, where a row consists of the last axes
 * along which elements are laid with a uniform stride, so that the address of the head of a row is computed
 * only for the remaining outer axes. It is effective for a tensor whose last axis is short.) */

/* set all elements of a tensor for a value. */
zTensor zTensorSetAll(zTensor t, double val)
{
  zArrayNRows rows;
  int i, j, s;
  double *p;

  zArrayNRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=zArrayNRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s ) *p = val;
  return t;
}

/* set all elements of a tensor for zero. */
zTensor zTensorZero(zTensor t)
{
  return zTensorSetAll( t, 0 );
}

/* set all elements of a tensor for uniform random numbers. */
zTensor zTensorRandUniform(zTensor t, double min, double max)
{
  zArrayNRows rows;
  int i, j, s;
  double *p;

  zArrayNRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=zArrayNRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s ) *p = zRandF( min, max );
  return t;
}

/* check sizes of tensors. */
static bool _zTensorSizeCheck(const zTensorStruct *t1, const zTensorStruct *t2)
{
  if( !zTensorSizeIsEqual( t1, t2 ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SIZE_MISMATCH );
    return false;
  }
  return true;
}

/* copy a tensor without checking the sizes. */
zTensor zTensorCopyNC(const zTensorStruct *src, zTensor dest)
{
  zArrayNRows rows;
  int i, j, ss, sd;
  double *ps, *pd;

  zArrayNRows2( &rows, src, dest );
  ss = zTensorRowStride( src );
  sd = zTensorRowStride( dest );
  for( i=0; i<rows.num; i++ ){
    ps = zArrayNRowsBuf( &rows, src, i );
    pd = zArrayNRowsBuf( &rows, dest, i );
    if( ss == 1 && sd == 1 )
      memmove( pd, ps, sizeof(double)*rows.len );
    else
      for( j=0; j<rows.len; j++, ps+=ss, pd+=sd ) *pd = *ps;
  }
  return dest;
}

/* copy a tensor. */
zTensor zTensorCopy(const zTensorStruct *src, zTensor dest)
{
  return _zTensorSizeCheck( src, dest ) ? zTensorCopyNC( src, dest ) : NULL;
}

/* clone a tensor. */
zTensor zTensorClone(const zTensorStruct *src)
{
  zTensor t;

  if( !( t = zAlloc( zTensorStruct, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( !zArrayNClone( src, t ) ){
    free( t );
    return NULL;
  }
  return t;
}

/* element-wise binary operation of tensors: t = t1 + k1 * t2 or t = t1 * t2. */
static zTensor _zTensorBinOp(const zTensorStruct *t1, const zTensorStruct *t2, double k, bool mul, zTensor t)
{
  zArrayNRows rows;
  int i, j, s1, s2, s;
  double *p1, *p2, *p;

  if( !_zTensorSizeCheck( t1, t2 ) || !_zTensorSizeCheck( t1, t ) ) return NULL;
  zArrayNRows3( &rows, t1, t2, t );
  s1 = zTensorRowStride( t1 );
  s2 = zTensorRowStride( t2 );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ ){
    p1 = zArrayNRowsBuf( &rows, t1, i );
    p2 = zArrayNRowsBuf( &rows, t2, i );
    p = zArrayNRowsBuf( &rows, t, i );
    if( mul )
      for( j=0; j<rows.len; j++, p1+=s1, p2+=s2, p+=s ) *p = *p1 * *p2;
    else
      for( j=0; j<rows.len; j++, p1+=s1, p2+=s2, p+=s ) *p = *p1 + k * *p2;
  }
  return t;
}

zTensor zTensorAdd(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t){ return _zTensorBinOp( t1, t2, 1, false, t ); }
zTensor zTensorSub(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t){ return _zTensorBinOp( t1, t2,-1, false, t ); }
zTensor zTensorMulElem(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t){ return _zTensorBinOp( t1, t2, 0, true, t ); }
zTensor zTensorCat(const zTensorStruct *t1, double k, const zTensorStruct *t2, zTensor t){ return _zTensorBinOp( t1, t2, k, false, t ); }
zTensor zTensorAddDRC(zTensor t, const zTensorStruct *src){ return _zTensorBinOp( t, src, 1, false, t ); }
zTensor zTensorSubDRC(zTensor t, const zTensorStruct *src){ return _zTensorBinOp( t, src,-1, false, t ); }
zTensor zTensorCatDRC(zTensor t, double k, const zTensorStruct *src){ return _zTensorBinOp( t, src, k, false, t ); }

/* multiply or divide a tensor by a scalar. */
static zTensor _zTensorScalarOp(const zTensorStruct *src, double k, bool div, zTensor dest)
{
  zArrayNRows rows;
  int i, j, ss, sd;
  double *ps, *pd;

  if( !_zTensorSizeCheck( src, dest ) ) return NULL;
  zArrayNRows2( &rows, src, dest );
  ss = zTensorRowStride( src );
  sd = zTensorRowStride( dest );
  for( i=0; i<rows.num; i++ ){
    ps = zArrayNRowsBuf( &rows, src, i );
    pd = zArrayNRowsBuf( &rows, dest, i );
    if( div )
      for( j=0; j<rows.len; j++, ps+=ss, pd+=sd ) *pd = *ps / k;
    else
      for( j=0; j<rows.len; j++, ps+=ss, pd+=sd ) *pd = k * *ps;
  }
  return dest;
}

/* multiply a tensor by a scalar. */
zTensor zTensorMul(const zTensorStruct *src, double k, zTensor dest)
{
  return _zTensorScalarOp( src, k, false, dest );
}

/* divide a tensor by a scalar. */
zTensor zTensorDiv(const zTensorStruct *src, double k, zTensor dest)
{
  double ki;

  if( k == 0 ){
    ZRUNERROR( ZM_ERR_ZERODIV );
    return NULL;
  }
  ki = 1.0 / k;
  /* multiplied by the reciprocal for faster computation, unless it is not a normal number. */
  return _zIsNormalDouble( ki ) ? _zTensorScalarOp( src, ki, false, dest ) : _zTensorScalarOp( src, k, true, dest );
}

zTensor zTensorMulDRC(zTensor t, double k){ return zTensorMul( t, k, t ); }
zTensor zTensorDivDRC(zTensor t, double k){ return zTensorDiv( t, k, t ); }

/* inner product of tensors. */
double zTensorDot(const zTensorStruct *t1, const zTensorStruct *t2)
{
  zArrayNRows rows;
  int i, j, s1, s2;
  double *p1, *p2, d = 0;

  if( !_zTensorSizeCheck( t1, t2 ) ) return 0;
  zArrayNRows2( &rows, t1, t2 );
  s1 = zTensorRowStride( t1 );
  s2 = zTensorRowStride( t2 );
  for( i=0; i<rows.num; i++ ){
    p1 = zArrayNRowsBuf( &rows, t1, i );
    p2 = zArrayNRowsBuf( &rows, t2, i );
    for( j=0; j<rows.len; j++, p1+=s1, p2+=s2 ) d += *p1 * *p2;
  }
  return d;
}

/* sum of squares of elements of a tensor. */
double zTensorSqrSum(const zTensorStruct *t)
{
  return zTensorDot( t, t );
}

/* maximum absolute value of elements of a tensor. */
double zTensorAbsMax(const zTensorStruct *t)
{
  zArrayNRows rows;
  int i, j, s;
  double *p, m = 0;

  zArrayNRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=zArrayNRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s )
      if( fabs( *p ) > m ) m = fabs( *p );
  return m;
}

/* check if two tensors are equal within a tolerance. */
static bool _zTensorEqual(const zTensorStruct *t1, const zTensorStruct *t2, double tol)
{
  zArrayNRows rows;
  int i, j, s1, s2;
  double *p1, *p2;

  if( !zTensorSizeIsEqual( t1, t2 ) ) return false;
  zArrayNRows2( &rows, t1, t2 );
  s1 = zTensorRowStride( t1 );
  s2 = zTensorRowStride( t2 );
  for( i=0; i<rows.num; i++ ){
    p1 = zArrayNRowsBuf( &rows, t1, i );
    p2 = zArrayNRowsBuf( &rows, t2, i );
    for( j=0; j<rows.len; j++, p1+=s1, p2+=s2 )
      if( !( fabs( *p1 - *p2 ) <= tol ) ) return false;
  }
  return true;
}

bool zTensorMatch(const zTensorStruct *t1, const zTensorStruct *t2){ return _zTensorEqual( t1, t2, 0 ); }
bool zTensorEqual(const zTensorStruct *t1, const zTensorStruct *t2, double tol){ return _zTensorEqual( t1, t2, tol ); }

/* structural change */

/* insert sub-tensors along an axis. */
bool zTensorInsert(zTensor t, int axis, int pos, int n, double val)
{
  return zArrayNInsert( t, axis, pos, n, &val );
}

/* delete sub-tensors along an axis. */
bool zTensorDelete(zTensor t, int axis, int pos, int n)
{
  return zArrayNDelete( t, axis, pos, n );
}

/* increase the capacity of an axis of a tensor. */
bool zTensorReserve(zTensor t, int axis, int capacity)
{
  return zArrayNReserve( t, axis, capacity );
}

/* decrease the capacities of a tensor to the sizes. */
bool zTensorShrink(zTensor t)
{
  return zArrayNShrink( t );
}

/* I/O in text format */

/* read the rank and the sizes of a tensor from a ZTK format processor. */
static int *_zTensorSizeFromZTK(ZTK *ztk, int *rank)
{
  int *size, i;

  if( !ZTKValPtr(ztk) ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    return NULL;
  }
  *rank = ZTKInt( ztk );
  if( *rank < 0 ){
    ZRUNERROR( ZEDA_ERR_ARRAYN_INVALID_RANK, *rank );
    return NULL;
  }
  if( !( size = zAlloc( int, *rank > 0 ? *rank : 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  for( i=0; i<*rank; i++ ){
    if( !ZTKValPtr(ztk) ){
      ZRUNERROR( ZM_ERR_TENSOR_READ );
      zFree( size );
      return NULL;
    }
    size[i] = ZTKInt( ztk );
  }
  return size;
}

/* read elements of a tensor from a ZTK format processor. */
static zTensor _zTensorElemFromZTK(zTensor t, ZTK *ztk)
{
  zArrayNRows rows;
  int i, j, s;
  double *p;

  zArrayNRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=zArrayNRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s ){
      if( !ZTKValPtr(ztk) ){
        ZRUNERROR( ZM_ERR_TENSOR_READ );
        return NULL;
      }
      *p = ZTKDouble( ztk );
    }
  return t;
}

/* read a tensor from a ZTK format processor. */
zTensor zTensorFromZTK(ZTK *ztk)
{
  zTensor t;
  int rank, *size;

  if( !( size = _zTensorSizeFromZTK( ztk, &rank ) ) ) return NULL;
  t = zTensorAlloc( rank, size );
  zFree( size );
  if( !t ) return NULL;
  if( !_zTensorElemFromZTK( t, ztk ) ){
    zTensorFree( t );
    return NULL;
  }
  return t;
}

/* read elements of an allocated tensor from a ZTK format processor. */
zTensor zTensorCopyFromZTK(zTensor t, ZTK *ztk)
{
  int rank, *size;
  bool ret;

  if( !( size = _zTensorSizeFromZTK( ztk, &rank ) ) ) return NULL;
  if( !( ret = zTensorSizeIs( t, rank, size ) ) )
    ZRUNERROR( ZM_ERR_TENSOR_SIZE_MISMATCH );
  zFree( size );
  return ret ? _zTensorElemFromZTK( t, ztk ) : NULL;
}

/* scan a tensor from a file. */
zTensor zTensorFScan(FILE *fp)
{
  zTensor t;
  int rank, *size, i, n;
  double *p;

  if( !zFInt( fp, &rank ) || rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    return NULL;
  }
  if( !( size = zAlloc( int, rank > 0 ? rank : 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  for( i=0; i<rank; i++ )
    if( !zFInt( fp, &size[i] ) ){
      ZRUNERROR( ZM_ERR_TENSOR_READ );
      zFree( size );
      return NULL;
    }
  t = zTensorAlloc( rank, size );
  zFree( size );
  if( !t ) return NULL;
  /* a newly allocated tensor is contiguous. */
  for( p=t->buf, n=zTensorElemNum(t), i=0; i<n; i++, p++ )
    if( !zFDouble( fp, p ) ){
      ZRUNERROR( ZM_ERR_TENSOR_READ );
      zTensorFree( t );
      return NULL;
    }
  return t;
}

/* print a tensor to a file. */
/* (elements are printed with 17 significant digits so that they are restored exactly.) */
void zTensorFPrint(FILE *fp, const zTensorStruct *t)
{
  int i, n, j, len, s, block;
  double *p;

  if( !t ){
    fprintf( fp, "(null tensor)\n" );
    return;
  }
  fprintf( fp, "%d (", t->rank );
  for( i=0; i<t->rank; i++ )
    fprintf( fp, "%s%d", i > 0 ? ", " : "", t->size[i] );
  fprintf( fp, ") {\n" );
  len = zTensorRowLen( t );
  s = zTensorRowStride( t );
  block = t->rank > 1 ? t->size[t->rank-2] : 1;
  if( zTensorElemNum( t ) > 0 )
    for( i=0, n=zTensorRowNum(t); i<n; i++ ){
      if( i > 0 && block > 0 && i % block == 0 ) fprintf( fp, "\n" );
      fprintf( fp, " " );
      for( p=zTensorRowBufNC(t,i), j=0; j<len; j++, p+=s )
        fprintf( fp, " %.17g", *p );
      fprintf( fp, "\n" );
    }
  fprintf( fp, "}\n" );
}

/* I/O in ZBD format */

/* write a tensor to a ZBD file. */
bool zTensorFWriteZBD(zBinFile *bf, const zTensorStruct *t)
{
  zArrayNRows rows;
  int i, j, s;
  double *p;

  if( zBinFileIntFWrite( bf, ZTENSOR_ZBD_TYPE_DOUBLE ) < 1 ||
      zBinFileIntFWrite( bf, t->rank ) < 1 ||
      zBinFileIntArrayFWrite( bf, t->size, t->rank ) < (size_t)t->rank ) goto FAILURE;
  if( zTensorElemNum( t ) == 0 ) return true;
  zArrayNRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ ){
    p = zArrayNRowsBuf( &rows, t, i );
    if( s == 1 ){
      if( zBinFileDoubleArrayFWrite( bf, p, rows.len ) < (size_t)rows.len ) goto FAILURE;
    } else
      for( j=0; j<rows.len; j++, p+=s )
        if( zBinFileDoubleFWrite( bf, *p ) < 1 ) goto FAILURE;
  }
  return true;
 FAILURE:
  ZRUNERROR( ZM_ERR_TENSOR_WRITE );
  return false;
}

/* read the type, the rank and the sizes of a tensor from a ZBD file. */
static int *_zTensorSizeFReadZBD(zBinFile *bf, int *rank)
{
  int type, *size;

  if( zBinFileIntFRead( bf, &type ) < 1 || zBinFileIntFRead( bf, rank ) < 1 ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    return NULL;
  }
  if( type != ZTENSOR_ZBD_TYPE_DOUBLE ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_TYPE, type );
    return NULL;
  }
  if( *rank < 0 ){
    ZRUNERROR( ZEDA_ERR_ARRAYN_INVALID_RANK, *rank );
    return NULL;
  }
  if( !( size = zAlloc( int, *rank > 0 ? *rank : 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( zBinFileIntArrayFRead( bf, size, *rank ) < (size_t)*rank ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    zFree( size );
    return NULL;
  }
  return size;
}

/* read elements of a tensor from a ZBD file. */
static zTensor _zTensorElemFReadZBD(zBinFile *bf, zTensor t)
{
  zArrayNRows rows;
  int i, j, s;
  double *p;

  if( zTensorElemNum( t ) == 0 ) return t;
  zArrayNRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ ){
    p = zArrayNRowsBuf( &rows, t, i );
    if( s == 1 ){
      if( zBinFileDoubleArrayFRead( bf, p, rows.len ) < (size_t)rows.len ) goto FAILURE;
    } else
      for( j=0; j<rows.len; j++, p+=s )
        if( zBinFileDoubleFRead( bf, p ) < 1 ) goto FAILURE;
  }
  return t;
 FAILURE:
  ZRUNERROR( ZM_ERR_TENSOR_READ );
  return NULL;
}

/* read a tensor from a ZBD file. */
zTensor zTensorFReadZBD(zBinFile *bf)
{
  zTensor t;
  int rank, *size;

  if( !( size = _zTensorSizeFReadZBD( bf, &rank ) ) ) return NULL;
  t = zTensorAlloc( rank, size );
  zFree( size );
  if( !t ) return NULL;
  if( !_zTensorElemFReadZBD( bf, t ) ){
    zTensorFree( t );
    return NULL;
  }
  return t;
}

/* read elements of an allocated tensor from a ZBD file. */
zTensor zTensorCopyFReadZBD(zBinFile *bf, zTensor t)
{
  int rank, *size;
  bool ret;

  if( !( size = _zTensorSizeFReadZBD( bf, &rank ) ) ) return NULL;
  if( !( ret = zTensorSizeIs( t, rank, size ) ) )
    ZRUNERROR( ZM_ERR_TENSOR_SIZE_MISMATCH );
  zFree( size );
  return ret ? _zTensorElemFReadZBD( bf, t ) : NULL;
}

/* ********************************************************** */
/* ring buffer of tensors
 * ********************************************************** */

/* allocate a ring buffer of tensors. */
bool zTensorRingAlloc(zTensorRing *ring, int len, int rank, const int size[], const int capacity[])
{
  int *s, *c, i;

  ring->data = NULL;
  ring->head = 0;
  if( len < 1 ){
    ZRUNERROR( ZM_ERR_TENSOR_RING_INVALID_LEN, len );
    return false;
  }
  if( rank < 0 ){
    ZRUNERROR( ZEDA_ERR_ARRAYN_INVALID_RANK, rank );
    return false;
  }
  if( !( s = zAlloc( int, 2*(rank+1) ) ) ){
    ZALLOCERROR();
    return false;
  }
  c = s + rank + 1;
  s[0] = c[0] = len;
  for( i=0; i<rank; i++ ){
    s[i+1] = size[i];
    c[i+1] = capacity ? capacity[i] : size[i];
  }
  ring->data = zTensorAllocCapacity( rank+1, s, c );
  zFree( s );
  return ring->data != NULL;
}

/* free a ring buffer of tensors. */
void zTensorRingFree(zTensorRing *ring)
{
  zTensorFree( ring->data );
  ring->data = NULL;
  ring->head = 0;
}

/* a temporary view of a tensor in a ring buffer, which has the same layout with zTensorStruct. */
/* (it is defined separately from zTensorStruct so as not to have the destructor in C++, since it shares
 * the sizes, the capacities and the strides with the ring buffer and must never be freed.) */
typedef struct{
  zArrayMode mode;
  int rank;
  int *size;
  int *capacity;
  int *stride;
  double *buf;
} _zTensorRingTmpViewStruct;

/* a temporary view of the i-th tensor of a ring buffer without allocation. */
/* (the view must not be passed to a function that frees or reallocates it.) */
static zTensor _zTensorRingTmpView(const zTensorStruct *data, int i, _zTensorRingTmpViewStruct *view)
{
  view->mode = ZEDA_ARRAY_BORROWED;
  view->rank = data->rank - 1;
  view->size = data->size + 1;
  view->capacity = data->capacity + 1;
  view->stride = data->stride + 1;
  view->buf = data->buf + i * data->stride[0];
  return (zTensor)view;
}

/* check if a ring buffer is allocated. */
static bool _zTensorRingIsAllocated(const zTensorRing *ring)
{
  if( !ring->data ){
    ZRUNERROR( ZM_ERR_TENSOR_RING_UNALLOCATED );
    return false;
  }
  return true;
}

/* push a tensor to a ring buffer. */
bool zTensorRingPush(zTensorRing *ring, const zTensorStruct *t)
{
  _zTensorRingTmpViewStruct view;

  if( !_zTensorRingIsAllocated( ring ) ) return false;
  if( !zTensorSizeIsEqual( t, _zTensorRingTmpView( ring->data, 0, &view ) ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SIZE_MISMATCH );
    return false;
  }
  ring->head = ( ring->head + 1 ) % zTensorRingLen( ring );
  zTensorCopyNC( t, _zTensorRingTmpView( ring->data, ring->head, &view ) );
  return true;
}

/* make a tensor borrow a tensor in a ring buffer. */
zTensor zTensorRingGet(const zTensorRing *ring, int k, zTensor view)
{
  int len;

  if( !_zTensorRingIsAllocated( ring ) ){
    zTensorDestroy( view );
    return NULL;
  }
  len = zTensorRingLen( ring );
  if( k < 0 || k >= len ){
    ZRUNERROR( ZEDA_ERR_ARRAYN_INVALID_RANGE, k, k+1, 0, len );
    zTensorDestroy( view );
    return NULL;
  }
  return zTensorSelect( ring->data, 0, ( ring->head - k + len ) % len, view );
}

/* set all tensors in a ring buffer for zero. */
void zTensorRingZero(zTensorRing *ring)
{
  if( ring->data ) zTensorZero( ring->data );
}

/* insert sub-tensors to tensors in a ring buffer. */
bool zTensorRingInsert(zTensorRing *ring, int axis, int pos, int n, double val)
{
  return _zTensorRingIsAllocated( ring ) && zTensorInsert( ring->data, axis+1, pos, n, val );
}

/* delete sub-tensors of tensors in a ring buffer. */
bool zTensorRingDelete(zTensorRing *ring, int axis, int pos, int n)
{
  return _zTensorRingIsAllocated( ring ) && zTensorDelete( ring->data, axis+1, pos, n );
}

/* increase the capacity of an axis of tensors in a ring buffer. */
bool zTensorRingReserve(zTensorRing *ring, int axis, int capacity)
{
  return _zTensorRingIsAllocated( ring ) && zTensorReserve( ring->data, axis+1, capacity );
}

/* decrease the capacities of tensors in a ring buffer to the sizes. */
bool zTensorRingShrink(zTensorRing *ring)
{
  return _zTensorRingIsAllocated( ring ) && zTensorShrink( ring->data );
}

/* change the length of a ring buffer. */
bool zTensorRingResize(zTensorRing *ring, int len)
{
  zTensor data;
  _zTensorRingTmpViewStruct src, dest;
  int *s, *c, i, m, oldlen, rank;

  if( !_zTensorRingIsAllocated( ring ) ) return false;
  if( len < 1 ){
    ZRUNERROR( ZM_ERR_TENSOR_RING_INVALID_LEN, len );
    return false;
  }
  if( ( oldlen = zTensorRingLen( ring ) ) == len ) return true;
  rank = ring->data->rank;
  if( !( s = zAlloc( int, 2*rank ) ) ){
    ZALLOCERROR();
    return false;
  }
  c = s + rank;
  for( i=0; i<rank; i++ ){
    s[i] = ring->data->size[i];
    c[i] = ring->data->capacity[i];
  }
  s[0] = c[0] = len;
  data = zTensorAllocCapacity( rank, s, c );
  zFree( s );
  if( !data ) return false;
  /* the latest m tensors are copied so that the latest one comes to the index m-1. */
  m = len < oldlen ? len : oldlen;
  for( i=0; i<m; i++ )
    zTensorCopyNC( _zTensorRingTmpView( ring->data, ( ring->head - i + oldlen ) % oldlen, &src ),
      _zTensorRingTmpView( data, m - 1 - i, &dest ) );
  zTensorFree( ring->data );
  ring->data = data;
  ring->head = m - 1;
  return true;
}
