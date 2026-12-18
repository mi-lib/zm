/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_data - data analysis.
 */

#include <zm/zm_data.h>
#include <zm/zm_ip.h>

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

/* internal function for smoothing a data sequence based on Savitzky-Golay's method.
 * The window of w samples is centered at each sample except at the both ends of the sequence,
 * where the first and the last windows are used. */
static bool _zDataSmoothSG(double src[], int size, int w, int dim, double dest[], double (*pexip_func)(const zPexIP*,double))
{
  zPexIP pc;
  zVec ts; /* timestamp */
  zVecStruct window;
  int wh, i;
  bool result = false;

  if( w < 1 || w > size ){
    ZRUNERROR( ZM_ERR_DATA_INVALID_WINDOW, w, size );
    return false;
  }
  zPexIPInit( &pc );
  if( !( ts = zVecAlloc( w ) ) ) return false;
  for( i=0; i<w; i++ ) zVecElemNC(ts,i) = i;
  zVecAssignArray( &window, w, src );
  if( !zPexIPCreateLSM( &pc, w-1, dim, ts, &window ) ) goto TERMINATE;
  wh = w / 2;
  for( i=0; i<wh; i++ ) dest[i] = pexip_func(&pc,i);
  for( ; i<=size-w+wh; i++ ){ /* the window starts from i-wh */
    if( i > wh ){
      zVecBufNC(&window)++;
      zPexIPFree( &pc );
      if( !zPexIPCreateLSM( &pc, w-1, dim, ts, &window ) ) goto TERMINATE;
    }
    dest[i] = pexip_func(&pc,wh);
  }
  for( ; i<size; i++ ) dest[i] = pexip_func(&pc,i-size+w); /* the last window starts from size-w */
  result = true;

 TERMINATE:
  zVecFree( ts );
  zPexIPFree( &pc );
  return result;
}

/* smooth a data sequence based on Savitzky-Golay's method */
bool zDataSmoothSG(double src[], int size, int w, int dim, double dest[])
{
  return _zDataSmoothSG( src, size, w, dim, dest, zPexIPVal );
}

/* smooth a data sequence based on Savitzky-Golay's method */
bool zDataSmoothVelSG(double src[], int size, int w, int dim, double dest[])
{
  return _zDataSmoothSG( src, size, w, dim, dest, zPexIPVel );
}

/* pick up peaks of a smoothed data sequence based on Savitzky-Golay's method. */
zIndex zDataPeakSG(double src[], int size, int w, int dim)
{
  zIndex peakidx = NULL;
  zIntList list;
  double *g;
  int i;

  zListInit( &list );
  if( !( g = zAlloc( double, size ) ) ) return NULL;
  if( !zDataSmoothVelSG( src, size, w, dim, g ) ) goto TERMINATE;
  size--;
  for( i=1; i<size; i++ )
    if( g[i-1] > 0 && g[i] < 0 )
      if( !zIntListAdd( &list, i ) ) goto TERMINATE;
  peakidx = zIndexCreateFromList( &list );
 TERMINATE:
  free( g );
  zListDestroy( zIntListCell, &list );
  return peakidx;
}
