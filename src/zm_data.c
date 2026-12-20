/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_data - data analysis.
 */

#include <zm/zm_data.h>

/* basic statistics computation */

/* maximum component of data. */
double zDataMax(const double *data, int size, int *im)
{
  int i, __im;
  double max;

  if( !im ) im = &__im;
  for( *im=0, max=data[0], i=1; i<size; i++ )
    if( data[i] > max ){
      max = data[i];
      *im = i;
    }
  return max;
}

/* minimum component of data. */
double zDataMin(const double *data, int size, int *im)
{
  int i, __im;
  double min;

  if( !im ) im = &__im;
  for( *im=0, min=data[0], i=1; i<size; i++ )
    if( data[i] < min ){
      min = data[i];
      *im = i;
    }
  return min;
}

/* minimum and maximum elements of data. */
void zDataMinMax(const double *data, int size, double *min, int *imin, double *max, int *imax)
{
  double __min, __max;
  int __imin, __imax;
  int i;

  if( !min ) min = &__min;
  if( !max ) max = &__max;
  if( !imin ) imin = &__imin;
  if( !imax ) imax = &__imax;
  *min = *max = data[( *imin = *imax = 0 )];
  for( i=0; i<size; i++ ){
    if( data[i] < *min ){
      *imin = i;
      *min = data[i];
    }
    if( data[i] > *max ){
      *imax = i;
      *max = data[i];
    }
  }
}

/* maximum absolute component of data. */
double zDataAbsMax(const double *data, int size, int *im)
{
  int i, __im;
  double val, max;

  if( !im ) im = &__im;
  for( *im=0, max=fabs( data[0] ), i=1; i<size; i++ )
    if( ( val = fabs( data[i] ) ) > max ){
      max = val;
      *im = i;
    }
  return max;
}

/* minimum absolute component of data. */
double zDataAbsMin(const double *data, int size, int *im)
{
  int i, __im;
  double val, min;

  if( !im ) im = &__im;
  for( *im=0, min=fabs( data[0] ), i=1; i<size; i++ )
    if( ( val = fabs( data[i] ) ) < min ){
      min = val;
      *im = i;
    }
  return min;
}

/* sum up all values of data. */
double zDataSum(const double *data, int size)
{
  double s=0, s_prev=0, q=0, r;
  int i;

  for( i=0; i<size; i++ ){
    s = s_prev + data[i];
    r = s - s_prev;
    q += data[i] - r;
    s_prev = s;
  }
  return _zIsFinite( s ) ? s + q : s; /* q is not-a-number if s overflows */
}

/* mean of all values of data. */
double zDataMean(const double *data, int size)
{
  return zDataSum( data, size ) / size;
}

/* calculate the variance of data. */
double zDataVar(const double *data, int size)
{
  int i;
  double mean, result;

  mean = zDataMean( data, size );
  for( result=0, i=0; i<size; i++ )
    result += zSqr( data[i] - mean );
  return result / size;
}

/* calculate the standard deviation of data. */
double zDataStandardDeviation(const double *data, int size)
{
  return sqrt( zDataVar( data, size ) );
}

/* check if a value is a member of data. */
bool zDataIsIncluded(const double *data, int size, double val, double tol)
{
  int i;

  for( i=0; i<size; i++ )
    if( zEqual( data[i], val, tol ) ) return true;
  return false;
}

/* check if the specified point is a peak. */
static bool _zDataIsPeak(double src[], int size, int i)
{
  if( i <= 0 || i >= size - 1 ) return false;
  return src[i] > src[i-1] && src[i] > src[i+1];
}

/* pick up peaks of a data sequence. */
zIndex zDataPeak(double src[], int size, int w)
{
  zIndex peakidx = NULL;
  zIntList list;
  zIntListCell *cp;
  int i;

  zListInit( &list );
  for( i=1; i<size; i++ ){
    if( _zDataIsPeak( src, size, i ) ){
      if( zListIsEmpty(&list) || i > zListHead(&list)->data + w ){
        if( !zIntListAdd( &list, i ) ) goto TERMINATE;
      } else
      if( src[i] > src[zListHead(&list)->data] ){
        zListDeleteHead( &list, &cp );
        free( cp );
        if( !zIntListAdd( &list, i ) ) goto TERMINATE;
      }
    }
  }
  peakidx = zIndexCreateFromList( &list );
 TERMINATE:
  zListDestroy( zIntListCell, &list );
  return peakidx;
}

/* an internal comparison function for zDataSort. */
static int _zDataSortCmp(void *v1, void *v2, void *dummy)
{
  if( *(double*)v1 > *(double*)v2 ) return 1;
  if( *(double*)v1 < *(double*)v2 ) return -1;
  return 0;
}

/* sort an array of double-precision floating-point values in the ascent order. */
double *zDataSort(double data[], int size)
{
  zQuickSort( data, size, sizeof(double), _zDataSortCmp, NULL );
  return data;
}

/* an internal comparison function for zDataSortIndex. */
static int _zDataSortIndexCmp(void *i1, void *i2, void *priv)
{
  if( ((double *)priv)[*(int*)i1] > ((double *)priv)[*(int*)i2] ) return 1;
  if( ((double *)priv)[*(int*)i1] < ((double *)priv)[*(int*)i2] ) return -1;
  return 0;
}

/* sort an integer vector in the ascent order of the corresponding samples. */
zIndex zDataSortIndex(double data[], int size, zIndex index)
{
  if( size != zIndexSize(index) ){
    ZRUNERROR( ZM_ERR_DATA_SIZEMISMATCH, size, zIndexSize(index) );
    return NULL;
  }
  zQuickSort( zArrayBuf(index), size, sizeof(int), _zDataSortIndexCmp, data );
  return index;
}

/* an internal comparison function for zDataSortAbsIndex. */
static int _zDataSortAbsIndexCmp(void *i1, void *i2, void *priv)
{
  double d1, d2;

  d1 = fabs( ((double *)priv)[*(int*)i1] );
  d2 = fabs( ((double *)priv)[*(int*)i2] );
  if( d1 > d2 ) return 1;
  if( d1 < d2 ) return -1;
  return 0;
}

/* sort an integer vector in the ascent order of absolute values of the corresponding samples. */
zIndex zDataSortAbsIndex(double data[], int size, zIndex index)
{
  if( size != zIndexSize(index) ){
    ZRUNERROR( ZM_ERR_DATA_SIZEMISMATCH, size, zIndexSize(index) );
    return NULL;
  }
  zQuickSort( zArrayBuf(index), size, sizeof(int), _zDataSortAbsIndexCmp, data );
  return index;
}

/* select data of an array of double-precision floating-point values at the designated position in the ascent order. */
double zDataSelect(double data[], int size, int select_order)
{
  int *index, *ip, i;

  if( !( index = zAlloc( int, size ) ) ){
    ZALLOCERROR();
    return NAN;
  }
  for( i=0; i<size; i++ ) index[i] = i;
  ip = (int *)zQuickSelect( index, size, sizeof(int), select_order, _zDataSortIndexCmp, data );
  if( ip ){
    i = *ip;
    free( index );
    return data[i];
  }
  return NAN;
}

/* median of an array of double-precision floating-point values. */
double zDataMedian(double data[], int size)
{
  double m1, m2;

  if( zIsOdd( size ) )
    return zDataSelect( data, size, ( size - 1 ) / 2 );
  m1 = zDataSelect( data, size, size/2 - 1 );
  m2 = zDataSelect( data, size, size/2 );
  return 0.5 * ( m1 + m2 );
}
