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

/* set strides of a tensor from capacities. */
static void _zTensorSetStride(int rank, const int capacity[], int stride[])
{
  int i, s = 1;

  for( i=rank-1; i>=0; i-- ){
    stride[i] = s;
    s *= capacity[i];
  }
}

/* product of integers. */
static int _zTensorProd(int n, const int val[])
{
  int i, p = 1;

  for( i=0; i<n; i++ ) p *= val[i];
  return p;
}

/* check if a shape is valid. */
static bool _zTensorShapeIsValid(int rank, const int shape[])
{
  int i;

  if( rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANK, rank );
    return false;
  }
  for( i=0; i<rank; i++ )
    if( shape[i] < 0 ){
      ZRUNERROR( ZM_ERR_TENSOR_INVALID_SIZE, shape[i], i );
      return false;
    }
  return true;
}

/* allocate a tensor with capacities. */
zTensor zTensorAllocCapacity(int rank, const int shape[], const int capacity[])
{
  zTensor t;
  int i, n;

  if( !_zTensorShapeIsValid( rank, shape ) ) return NULL;
  /* the structure and the arrays of shape, capacity and stride are allocated at once. */
  if( !( t = (zTensor)zAlloc( char, sizeof(zTensorStruct) + sizeof(int) * 3 * ( rank > 0 ? rank : 1 ) ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  t->rank = rank;
  t->shape = (int *)( t + 1 );
  t->capacity = t->shape + rank;
  t->stride = t->capacity + rank;
  for( i=0; i<rank; i++ ){
    t->shape[i] = shape[i];
    t->capacity[i] = capacity && capacity[i] > shape[i] ? capacity[i] : shape[i];
  }
  _zTensorSetStride( rank, t->capacity, t->stride );
  t->buf = NULL;
  if( ( n = _zTensorProd( rank, t->capacity ) ) > 0 && !( t->buf = zAlloc( double, n ) ) ){
    ZALLOCERROR();
    zFree( t );
    return NULL;
  }
  return t;
}

/* allocate a tensor. */
zTensor zTensorAlloc(int rank, const int shape[])
{
  return zTensorAllocCapacity( rank, shape, NULL );
}

/* allocate a tensor of a shape given by variable arguments. */
zTensor zTensorAllocList(int rank, ...)
{
  zTensor t;
  int *shape, i;
  va_list args;

  if( rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANK, rank );
    return NULL;
  }
  if( rank == 0 ) return zTensorAlloc( 0, NULL );
  if( !( shape = zAlloc( int, rank ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  va_start( args, rank );
  for( i=0; i<rank; i++ ) shape[i] = va_arg( args, int );
  va_end( args );
  t = zTensorAlloc( rank, shape );
  zFree( shape );
  return t;
}

/* free a tensor. */
void zTensorFree(zTensor t)
{
  if( !t ) return;
  zFree( t->buf );
  zFree( t );
}

/* make a view of an array. */
zTensor zTensorAssign(zTensor t, int rank, int shape[], int stride[], double *buf)
{
  t->rank = rank;
  t->shape = shape;
  t->capacity = NULL;
  t->stride = stride;
  t->buf = buf;
  return t;
}

/* make a contiguous view of an array. */
zTensor zTensorAssignContiguous(zTensor t, int rank, int shape[], int stride[], double *buf)
{
  _zTensorSetStride( rank, shape, stride );
  return zTensorAssign( t, rank, shape, stride, buf );
}

/* check if an axis is valid. */
static bool _zTensorAxisIsValid(const zTensorStruct *t, int axis)
{
  if( axis < 0 || axis >= t->rank ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_AXIS, axis, t->rank );
    return false;
  }
  return true;
}

/* check if a range along an axis is valid. */
static bool _zTensorRangeIsValid(const zTensorStruct *t, int axis, int start, int len)
{
  if( !_zTensorAxisIsValid( t, axis ) ) return false;
  if( start < 0 || len < 0 || start + len > t->shape[axis] ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANGE, start, start+len, axis, t->shape[axis] );
    return false;
  }
  return true;
}

/* view of a sub-tensor at a position along an axis. */
zTensor zTensorSelect(const zTensorStruct *src, int axis, int pos, zTensor view, int shape[], int stride[])
{
  int i, j;

  if( !_zTensorRangeIsValid( src, axis, pos, 1 ) ) return NULL;
  for( j=0, i=0; i<src->rank; i++ ){
    if( i == axis ) continue;
    shape[j] = src->shape[i];
    stride[j++] = src->stride[i];
  }
  return zTensorAssign( view, src->rank-1, shape, stride, src->buf + pos * src->stride[axis] );
}

/* view of a range of sub-tensors along an axis. */
zTensor zTensorSlice(const zTensorStruct *src, int axis, int start, int len, zTensor view, int shape[], int stride[])
{
  int i;

  if( !_zTensorRangeIsValid( src, axis, start, len ) ) return NULL;
  for( i=0; i<src->rank; i++ ){
    shape[i] = src->shape[i];
    stride[i] = src->stride[i];
  }
  shape[axis] = len;
  return zTensorAssign( view, src->rank, shape, stride, src->buf + start * src->stride[axis] );
}

/* number of elements of a tensor. */
int zTensorElemNum(const zTensorStruct *t)
{
  return _zTensorProd( t->rank, t->shape );
}

/* check if two tensors have the same shape. */
bool zTensorShapeIsEqual(const zTensorStruct *t1, const zTensorStruct *t2)
{
  return zTensorShapeIs( t1, t2->rank, t2->shape );
}

/* check if a tensor has a given shape. */
bool zTensorShapeIs(const zTensorStruct *t, int rank, const int shape[])
{
  int i;

  if( t->rank != rank ) return false;
  for( i=0; i<rank; i++ )
    if( t->shape[i] != shape[i] ) return false;
  return true;
}

/* pointer to an element of a tensor without checking the index. */
double *zTensorElemPtrNC(const zTensorStruct *t, const int idx[])
{
  int i, offset = 0;

  for( i=0; i<t->rank; i++ ) offset += idx[i] * t->stride[i];
  return t->buf + offset;
}

/* pointer to an element of a tensor. */
double *zTensorElemPtr(const zTensorStruct *t, const int idx[])
{
  int i;

  for( i=0; i<t->rank; i++ )
    if( idx[i] < 0 || idx[i] >= t->shape[i] ) return NULL;
  return zTensorElemPtrNC( t, idx );
}

/* number of rows of a tensor. */
int zTensorRowNum(const zTensorStruct *t)
{
  return t->rank > 0 ? _zTensorProd( t->rank-1, t->shape ) : 1;
}

/* pointer to the first element of a row of a tensor. */
/* (the index of the row is decomposed into indices of axes by division, so that no work array is needed.) */
double *zTensorRowBufNC(const zTensorStruct *t, int i)
{
  int axis, offset = 0;

  for( axis=t->rank-2; axis>=0; axis-- ){
    offset += ( i % t->shape[axis] ) * t->stride[axis];
    i /= t->shape[axis];
  }
  return t->buf + offset;
}

/* view a tensor of rank 1 as a vector. */
zVec zTensorToVec(const zTensorStruct *t, zVec v)
{
  if( t->rank != 1 || ( t->shape[0] > 1 && t->stride[0] != 1 ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SHAPE_MISMATCH );
    return NULL;
  }
  zVecAssignArray( v, t->shape[0], t->buf );
  return v;
}

/* view a tensor of rank 2 as a matrix. */
zMat zTensorToMat(const zTensorStruct *t, zMat m)
{
  if( t->rank != 2 || ( t->shape[1] > 1 && t->stride[1] != 1 ) ||
      ( t->shape[0] > 1 && t->stride[0] < t->shape[1] ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SHAPE_MISMATCH );
    return NULL;
  }
  zMatAssignArray( m, t->shape[0], t->shape[1], t->buf );
  zMatRowCapacity(m) = t->shape[0];
  zMatColCapacity(m) = t->shape[0] > 1 ? t->stride[0] : t->shape[1];
  return m;
}

/* element-wise operations */

/* (Element-wise operations scan a tensor row by row, where a row consists of the last axes along which
 * elements are laid with a uniform stride, so that the address of the head of a row is computed only
 * for the remaining outer axes. It is effective for a tensor whose last axis is short.) */

/* offset of the n-th block of the axes before an axis. */
static int _zTensorOuterOffset(const zTensorStruct *t, int axis, int i)
{
  int a, offset = 0;

  for( a=axis-1; a>=0; a-- ){
    offset += ( i % t->shape[a] ) * t->stride[a];
    i /= t->shape[a];
  }
  return offset;
}

/* the first of the last axes of a tensor along which elements are laid with a uniform stride. */
static int _zTensorUniformAxis(const zTensorStruct *t)
{
  int a;

  for( a=t->rank-1; a>0; a-- )
    if( t->stride[a-1] != t->shape[a] * t->stride[a] ) break;
  return a > 0 ? a : 0;
}

/* rows of tensors of the same shape to be scanned. */
typedef struct{
  int axis; /* the first axis of a row */
  int num;  /* number of rows */
  int len;  /* number of elements of a row */
} _zTensorRows;

/* rows of a tensor, each of which consists of axes after an axis. */
static _zTensorRows *_zTensorRowsInit(_zTensorRows *rows, const zTensorStruct *t, int axis)
{
  rows->axis = axis;
  rows->num = _zTensorProd( axis, t->shape );
  rows->len = _zTensorProd( t->rank - axis, t->shape + axis );
  return rows;
}

/* rows of a tensor. */
#define _zTensorRows1(rows,t)    _zTensorRowsInit( rows, t, _zTensorUniformAxis( t ) )
/* rows common to two tensors of the same shape. */
#define _zTensorRows2(rows,t1,t2) _zTensorRowsInit( rows, t1, zMax( _zTensorUniformAxis( t1 ), _zTensorUniformAxis( t2 ) ) )
/* rows common to three tensors of the same shape. */
#define _zTensorRows3(rows,t1,t2,t3) _zTensorRowsInit( rows, t1, zMax( zMax( _zTensorUniformAxis( t1 ), _zTensorUniformAxis( t2 ) ), _zTensorUniformAxis( t3 ) ) )

/* pointer to the head of the i-th row of a tensor. */
#define _zTensorRowsBuf(rows,t,i) ( (t)->buf + _zTensorOuterOffset( t, (rows)->axis, i ) )

/* set all elements of a tensor for a value. */
zTensor zTensorSetAll(zTensor t, double val)
{
  _zTensorRows rows;
  int i, j, s;
  double *p;

  _zTensorRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=_zTensorRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s ) *p = val;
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
  _zTensorRows rows;
  int i, j, s;
  double *p;

  _zTensorRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=_zTensorRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s ) *p = zRandF( min, max );
  return t;
}

/* check shapes of tensors. */
static bool _zTensorShapeCheck(const zTensorStruct *t1, const zTensorStruct *t2)
{
  if( !zTensorShapeIsEqual( t1, t2 ) ){
    ZRUNERROR( ZM_ERR_TENSOR_SHAPE_MISMATCH );
    return false;
  }
  return true;
}

/* copy a tensor without checking the shapes. */
zTensor zTensorCopyNC(const zTensorStruct *src, zTensor dest)
{
  _zTensorRows rows;
  int i, j, ss, sd;
  double *ps, *pd;

  _zTensorRows2( &rows, src, dest );
  ss = zTensorRowStride( src );
  sd = zTensorRowStride( dest );
  for( i=0; i<rows.num; i++ ){
    ps = _zTensorRowsBuf( &rows, src, i );
    pd = _zTensorRowsBuf( &rows, dest, i );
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
  return _zTensorShapeCheck( src, dest ) ? zTensorCopyNC( src, dest ) : NULL;
}

/* clone a tensor. */
zTensor zTensorClone(const zTensorStruct *src)
{
  zTensor t;

  if( !( t = zTensorAllocCapacity( src->rank, src->shape, src->capacity ) ) ) return NULL;
  return zTensorCopyNC( src, t );
}

/* element-wise binary operation of tensors: t = t1 + k1 * t2 or t = t1 * t2. */
static zTensor _zTensorBinOp(const zTensorStruct *t1, const zTensorStruct *t2, double k, bool mul, zTensor t)
{
  _zTensorRows rows;
  int i, j, s1, s2, s;
  double *p1, *p2, *p;

  if( !_zTensorShapeCheck( t1, t2 ) || !_zTensorShapeCheck( t1, t ) ) return NULL;
  _zTensorRows3( &rows, t1, t2, t );
  s1 = zTensorRowStride( t1 );
  s2 = zTensorRowStride( t2 );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ ){
    p1 = _zTensorRowsBuf( &rows, t1, i );
    p2 = _zTensorRowsBuf( &rows, t2, i );
    p = _zTensorRowsBuf( &rows, t, i );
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

/* multiply a tensor by a scalar. */
zTensor zTensorMul(const zTensorStruct *src, double k, zTensor dest)
{
  _zTensorRows rows;
  int i, j, ss, sd;
  double *ps, *pd;

  if( !_zTensorShapeCheck( src, dest ) ) return NULL;
  _zTensorRows2( &rows, src, dest );
  ss = zTensorRowStride( src );
  sd = zTensorRowStride( dest );
  for( i=0; i<rows.num; i++ ){
    ps = _zTensorRowsBuf( &rows, src, i );
    pd = _zTensorRowsBuf( &rows, dest, i );
    for( j=0; j<rows.len; j++, ps+=ss, pd+=sd ) *pd = k * *ps;
  }
  return dest;
}

zTensor zTensorMulDRC(zTensor t, double k){ return zTensorMul( t, k, t ); }

/* inner product of tensors. */
double zTensorDot(const zTensorStruct *t1, const zTensorStruct *t2)
{
  _zTensorRows rows;
  int i, j, s1, s2;
  double *p1, *p2, d = 0;

  if( !_zTensorShapeCheck( t1, t2 ) ) return 0;
  _zTensorRows2( &rows, t1, t2 );
  s1 = zTensorRowStride( t1 );
  s2 = zTensorRowStride( t2 );
  for( i=0; i<rows.num; i++ ){
    p1 = _zTensorRowsBuf( &rows, t1, i );
    p2 = _zTensorRowsBuf( &rows, t2, i );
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
  _zTensorRows rows;
  int i, j, s;
  double *p, m = 0;

  _zTensorRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=_zTensorRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s )
      if( fabs( *p ) > m ) m = fabs( *p );
  return m;
}

/* check if two tensors are equal within a tolerance. */
static bool _zTensorEqual(const zTensorStruct *t1, const zTensorStruct *t2, double tol)
{
  _zTensorRows rows;
  int i, j, s1, s2;
  double *p1, *p2;

  if( !zTensorShapeIsEqual( t1, t2 ) ) return false;
  _zTensorRows2( &rows, t1, t2 );
  s1 = zTensorRowStride( t1 );
  s2 = zTensorRowStride( t2 );
  for( i=0; i<rows.num; i++ ){
    p1 = _zTensorRowsBuf( &rows, t1, i );
    p2 = _zTensorRowsBuf( &rows, t2, i );
    for( j=0; j<rows.len; j++, p1+=s1, p2+=s2 )
      if( !( fabs( *p1 - *p2 ) <= tol ) ) return false;
  }
  return true;
}

bool zTensorMatch(const zTensorStruct *t1, const zTensorStruct *t2){ return _zTensorEqual( t1, t2, 0 ); }
bool zTensorEqual(const zTensorStruct *t1, const zTensorStruct *t2, double tol){ return _zTensorEqual( t1, t2, tol ); }

/* structural change */

/* check if the size of a tensor can be changed. */
static bool _zTensorIsResizable(const zTensorStruct *t)
{
  if( !zTensorHasCapacity( t ) ){
    ZRUNERROR( ZM_ERR_TENSOR_VIEW );
    return false;
  }
  return true;
}

/* insert sub-tensors along an axis. */
bool zTensorInsert(zTensor t, int axis, int pos, int n, double val)
{
  int i, nouter;
  double *base, *p, *pe;

  if( !_zTensorIsResizable( t ) || !_zTensorAxisIsValid( t, axis ) ) return false;
  if( pos < 0 || n < 0 || pos > t->shape[axis] ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANGE, pos, pos+n, axis, t->shape[axis] );
    return false;
  }
  if( t->shape[axis] + n > t->capacity[axis] ){
    ZRUNERROR( ZM_ERR_TENSOR_CAPACITY, t->capacity[axis], axis, t->shape[axis] + n );
    return false;
  }
  if( n == 0 ) return true;
  nouter = _zTensorProd( axis, t->shape );
  for( i=0; i<nouter; i++ ){
    base = t->buf + _zTensorOuterOffset( t, axis, i );
    memmove( base + (pos+n)*t->stride[axis], base + pos*t->stride[axis],
      sizeof(double) * ( t->shape[axis] - pos ) * t->stride[axis] );
    for( p=base+pos*t->stride[axis], pe=p+n*t->stride[axis]; p<pe; p++ ) *p = val;
  }
  t->shape[axis] += n;
  return true;
}

/* delete sub-tensors along an axis. */
bool zTensorDelete(zTensor t, int axis, int pos, int n)
{
  int i, nouter;
  double *base;

  if( !_zTensorIsResizable( t ) || !_zTensorRangeIsValid( t, axis, pos, n ) ) return false;
  if( n == 0 ) return true;
  nouter = _zTensorProd( axis, t->shape );
  for( i=0; i<nouter; i++ ){
    base = t->buf + _zTensorOuterOffset( t, axis, i );
    memmove( base + pos*t->stride[axis], base + (pos+n)*t->stride[axis],
      sizeof(double) * ( t->shape[axis] - pos - n ) * t->stride[axis] );
  }
  t->shape[axis] -= n;
  return true;
}

/* reallocate the buffer of a tensor with new capacities. */
static bool _zTensorRealloc(zTensor t, const int capacity[])
{
  zTensorStruct tmp;
  int *stride, i, n;
  double *buf = NULL;

  if( !( stride = zAlloc( int, t->rank > 0 ? t->rank : 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  _zTensorSetStride( t->rank, capacity, stride );
  if( ( n = _zTensorProd( t->rank, capacity ) ) > 0 && !( buf = zAlloc( double, n ) ) ){
    ZALLOCERROR();
    zFree( stride );
    return false;
  }
  if( zTensorElemNum( t ) > 0 )
    zTensorCopyNC( t, zTensorAssign( &tmp, t->rank, t->shape, stride, buf ) );
  for( i=0; i<t->rank; i++ ){
    t->capacity[i] = capacity[i];
    t->stride[i] = stride[i];
  }
  zFree( t->buf );
  t->buf = buf;
  zFree( stride );
  return true;
}

/* increase the capacity of an axis of a tensor. */
bool zTensorReserve(zTensor t, int axis, int capacity)
{
  int *cap, i;
  bool ret;

  if( !_zTensorIsResizable( t ) || !_zTensorAxisIsValid( t, axis ) ) return false;
  if( capacity <= t->capacity[axis] ) return true;
  if( !( cap = zAlloc( int, t->rank ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( i=0; i<t->rank; i++ ) cap[i] = t->capacity[i];
  cap[axis] = capacity;
  ret = _zTensorRealloc( t, cap );
  zFree( cap );
  return ret;
}

/* decrease the capacities of a tensor to the sizes. */
bool zTensorShrink(zTensor t)
{
  int i;

  if( !_zTensorIsResizable( t ) ) return false;
  for( i=0; i<t->rank; i++ )
    if( t->capacity[i] != t->shape[i] ) break;
  if( i == t->rank ) return true;
  return _zTensorRealloc( t, t->shape );
}

/* I/O in text format */

/* read the rank and the shape of a tensor from a ZTK format processor. */
static int *_zTensorShapeFromZTK(ZTK *ztk, int *rank)
{
  int *shape, i;

  if( !ZTKValPtr(ztk) ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    return NULL;
  }
  *rank = ZTKInt( ztk );
  if( *rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANK, *rank );
    return NULL;
  }
  if( !( shape = zAlloc( int, *rank > 0 ? *rank : 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  for( i=0; i<*rank; i++ ){
    if( !ZTKValPtr(ztk) ){
      ZRUNERROR( ZM_ERR_TENSOR_READ );
      zFree( shape );
      return NULL;
    }
    shape[i] = ZTKInt( ztk );
  }
  return shape;
}

/* read elements of a tensor from a ZTK format processor. */
static zTensor _zTensorElemFromZTK(zTensor t, ZTK *ztk)
{
  _zTensorRows rows;
  int i, j, s;
  double *p;

  _zTensorRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ )
    for( p=_zTensorRowsBuf(&rows,t,i), j=0; j<rows.len; j++, p+=s ){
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
  int rank, *shape;

  if( !( shape = _zTensorShapeFromZTK( ztk, &rank ) ) ) return NULL;
  t = zTensorAlloc( rank, shape );
  zFree( shape );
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
  int rank, *shape;
  bool ret;

  if( !( shape = _zTensorShapeFromZTK( ztk, &rank ) ) ) return NULL;
  if( !( ret = zTensorShapeIs( t, rank, shape ) ) )
    ZRUNERROR( ZM_ERR_TENSOR_SHAPE_MISMATCH );
  zFree( shape );
  return ret ? _zTensorElemFromZTK( t, ztk ) : NULL;
}

/* scan a tensor from a file. */
zTensor zTensorFScan(FILE *fp)
{
  zTensor t;
  int rank, *shape, i, n;
  double *p;

  if( !zFInt( fp, &rank ) || rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    return NULL;
  }
  if( !( shape = zAlloc( int, rank > 0 ? rank : 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  for( i=0; i<rank; i++ )
    if( !zFInt( fp, &shape[i] ) ){
      ZRUNERROR( ZM_ERR_TENSOR_READ );
      zFree( shape );
      return NULL;
    }
  t = zTensorAlloc( rank, shape );
  zFree( shape );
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
    fprintf( fp, "%s%d", i > 0 ? ", " : "", t->shape[i] );
  fprintf( fp, ") {\n" );
  len = zTensorRowLen( t );
  s = zTensorRowStride( t );
  block = t->rank > 1 ? t->shape[t->rank-2] : 1;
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
  _zTensorRows rows;
  int i, j, s;
  double *p;

  if( zBinFileIntFWrite( bf, ZTENSOR_ZBD_TYPE_DOUBLE ) < 1 ||
      zBinFileIntFWrite( bf, t->rank ) < 1 ||
      zBinFileIntArrayFWrite( bf, t->shape, t->rank ) < (size_t)t->rank ) goto FAILURE;
  if( zTensorElemNum( t ) == 0 ) return true;
  _zTensorRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ ){
    p = _zTensorRowsBuf( &rows, t, i );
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

/* read the type, the rank and the shape of a tensor from a ZBD file. */
static int *_zTensorShapeFReadZBD(zBinFile *bf, int *rank)
{
  int type, *shape;

  if( zBinFileIntFRead( bf, &type ) < 1 || zBinFileIntFRead( bf, rank ) < 1 ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    return NULL;
  }
  if( type != ZTENSOR_ZBD_TYPE_DOUBLE ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_TYPE, type );
    return NULL;
  }
  if( *rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANK, *rank );
    return NULL;
  }
  if( !( shape = zAlloc( int, *rank > 0 ? *rank : 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( zBinFileIntArrayFRead( bf, shape, *rank ) < (size_t)*rank ){
    ZRUNERROR( ZM_ERR_TENSOR_READ );
    zFree( shape );
    return NULL;
  }
  if( !_zTensorShapeIsValid( *rank, shape ) ){
    zFree( shape );
    return NULL;
  }
  return shape;
}

/* read elements of a tensor from a ZBD file. */
static zTensor _zTensorElemFReadZBD(zBinFile *bf, zTensor t)
{
  _zTensorRows rows;
  int i, j, s;
  double *p;

  if( zTensorElemNum( t ) == 0 ) return t;
  _zTensorRows1( &rows, t );
  s = zTensorRowStride( t );
  for( i=0; i<rows.num; i++ ){
    p = _zTensorRowsBuf( &rows, t, i );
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
  int rank, *shape;

  if( !( shape = _zTensorShapeFReadZBD( bf, &rank ) ) ) return NULL;
  t = zTensorAlloc( rank, shape );
  zFree( shape );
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
  int rank, *shape;
  bool ret;

  if( !( shape = _zTensorShapeFReadZBD( bf, &rank ) ) ) return NULL;
  if( !( ret = zTensorShapeIs( t, rank, shape ) ) )
    ZRUNERROR( ZM_ERR_TENSOR_SHAPE_MISMATCH );
  zFree( shape );
  return ret ? _zTensorElemFReadZBD( bf, t ) : NULL;
}

/* ********************************************************** */
/* ring buffer of tensors
 * ********************************************************** */

/* allocate a ring buffer of tensors. */
bool zTensorRingAlloc(zTensorRing *ring, int len, int rank, const int shape[], const int capacity[])
{
  int *s, *c, i;

  ring->data = NULL;
  ring->head = 0;
  if( len < 1 ){
    ZRUNERROR( ZM_ERR_TENSOR_RING_INVALID_LEN, len );
    return false;
  }
  if( rank < 0 ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANK, rank );
    return false;
  }
  if( !( s = zAlloc( int, 2*(rank+1) ) ) ){
    ZALLOCERROR();
    return false;
  }
  c = s + rank + 1;
  s[0] = c[0] = len;
  for( i=0; i<rank; i++ ){
    s[i+1] = shape[i];
    c[i+1] = capacity ? capacity[i] : shape[i];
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

/* push a tensor to a ring buffer. */
bool zTensorRingPush(zTensorRing *ring, const zTensorStruct *t)
{
  zTensorStruct view;
  int i;

  if( t->rank != ring->data->rank - 1 ) goto FAILURE;
  for( i=0; i<t->rank; i++ )
    if( t->shape[i] != ring->data->shape[i+1] ) goto FAILURE;
  ring->head = ( ring->head + 1 ) % zTensorRingLen( ring );
  /* the view shares the shape and the stride arrays of the ring except the time axis. */
  zTensorAssign( &view, t->rank, ring->data->shape+1, ring->data->stride+1,
    ring->data->buf + ring->head * ring->data->stride[0] );
  zTensorCopyNC( t, &view );
  return true;
 FAILURE:
  ZRUNERROR( ZM_ERR_TENSOR_SHAPE_MISMATCH );
  return false;
}

/* view of a tensor in a ring buffer. */
zTensor zTensorRingGet(const zTensorRing *ring, int k, zTensor view, int shape[], int stride[])
{
  int len;

  len = zTensorRingLen( ring );
  if( k < 0 || k >= len ){
    ZRUNERROR( ZM_ERR_TENSOR_INVALID_RANGE, k, k+1, 0, len );
    return NULL;
  }
  return zTensorSelect( ring->data, 0, ( ring->head - k + len ) % len, view, shape, stride );
}

/* set all tensors in a ring buffer for zero. */
void zTensorRingZero(zTensorRing *ring)
{
  zTensorZero( ring->data );
}

/* insert sub-tensors to tensors in a ring buffer. */
bool zTensorRingInsert(zTensorRing *ring, int axis, int pos, int n, double val)
{
  return zTensorInsert( ring->data, axis+1, pos, n, val );
}

/* delete sub-tensors of tensors in a ring buffer. */
bool zTensorRingDelete(zTensorRing *ring, int axis, int pos, int n)
{
  return zTensorDelete( ring->data, axis+1, pos, n );
}

/* increase the capacity of an axis of tensors in a ring buffer. */
bool zTensorRingReserve(zTensorRing *ring, int axis, int capacity)
{
  return zTensorReserve( ring->data, axis+1, capacity );
}

/* decrease the capacities of tensors in a ring buffer to the sizes. */
bool zTensorRingShrink(zTensorRing *ring)
{
  return zTensorShrink( ring->data );
}

/* change the length of a ring buffer. */
bool zTensorRingResize(zTensorRing *ring, int len)
{
  zTensor data;
  zTensorStruct src, dest;
  int *s, *c, i, m, oldlen, rank;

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
    s[i] = ring->data->shape[i];
    c[i] = ring->data->capacity[i];
  }
  s[0] = c[0] = len;
  data = zTensorAllocCapacity( rank, s, c );
  zFree( s );
  if( !data ) return false;
  /* the latest m tensors are copied so that the latest one comes to the index m-1. */
  m = len < oldlen ? len : oldlen;
  for( i=0; i<m; i++ ){
    zTensorAssign( &src, rank-1, ring->data->shape+1, ring->data->stride+1,
      ring->data->buf + ( ( ring->head - i + oldlen ) % oldlen ) * ring->data->stride[0] );
    zTensorAssign( &dest, rank-1, data->shape+1, data->stride+1,
      data->buf + ( m - 1 - i ) * data->stride[0] );
    zTensorCopyNC( &src, &dest );
  }
  zTensorFree( ring->data );
  ring->data = data;
  ring->head = m - 1;
  return true;
}
