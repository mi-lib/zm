/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_savgol - Savitzky-Golay's smoothing filter.
 */

#include <zm/zm_savgol.h>

/* internal function for smoothing a data sequence based on Savitzky-Golay's method.
 * The window of w samples is centered at each sample except at the both ends of the sequence,
 * where the first and the last windows are used. */
static bool _zSavGol(double src[], int size, int w, int dim, double dest[], double (*pexip_func)(const zPexIP*,double))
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
bool zSavGol(double src[], int size, int w, int dim, double dest[])
{
  return _zSavGol( src, size, w, dim, dest, zPexIPVal );
}

/* smooth a data sequence based on Savitzky-Golay's method */
bool zSavGolDiff(double src[], int size, int w, int dim, double dest[])
{
  return _zSavGol( src, size, w, dim, dest, zPexIPVel );
}

/* pick up peaks of a smoothed data sequence based on Savitzky-Golay's method. */
zIndex zSavGolPeak(double src[], int size, int w, int dim)
{
  zIndex peakidx = NULL;
  zIntList list;
  double *g;
  int i;

  zListInit( &list );
  if( !( g = zAlloc( double, size ) ) ) return NULL;
  if( !zSavGolDiff( src, size, w, dim, g ) ) goto TERMINATE;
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
