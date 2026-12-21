/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_list - vector list class.
 */

#include <zm/zm_vec.h>

/* create a vector list cell with a clone of a vector. */
static zVecListCell *_zVecListCellCreate(zVec v)
{
  zVecListCell *cell;

  if( !( cell = zAlloc( zVecListCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( !( cell->data = zVecClone( v ) ) ){
    zFree( cell );
    return NULL;
  }
  return cell;
}

/* ********************************************************** */
/* vector list class.
 * ********************************************************** */

/* insert a vector list cell at the head of a list. */
zVecListCell *zVecListInsertHead(zVecList *list, zVec v)
{
  zVecListCell *cell;

  if( ( cell = _zVecListCellCreate( v ) ) )
    zListInsertHead( list, cell );
  return cell;
}

/* insert a vector list cell at the tail of a list. */
zVecListCell *zVecListInsertTail(zVecList *list, zVec v)
{
  zVecListCell *cell;

  if( ( cell = _zVecListCellCreate( v ) ) )
    zListInsertTail( list, cell );
  return cell;
}

/* destroy a vector list. */
void zVecListDestroy(zVecList *list)
{
  zVecListCell *cell;

  while( !zListIsEmpty( list ) ){
    zListDeleteHead( list, &cell );
    zVecFree( cell->data );
    zFree( cell );
  }
}

/* find the nearest neighbor of a vector by a naive algorithm. */
double zVecListNN(const zVecList *list, const zVec v, zVec *nn)
{
  zVecListCell *cell;
  double d2, dmin2;

  *nn = NULL;
  dmin2 = HUGE_VAL;
  zListForEach( list, cell )
    if( ( d2 = zVecSqrDist( cell->data, v ) ) < dmin2 ){
      dmin2 = d2;
      *nn = cell->data;
    }
  return sqrt( dmin2 );
}

/* default distance function for Ramer-Douglas-Peucker algorithm. */
static double _zVecEdgeDistRDP(const zVec v, const zVec v1, const zVec v2, void *dummy)
{
  return zVecEdgeDist( v, v1, v2 );
}

/* internal recursive function or Ramer-Douglas-Peucker algorithm. */
static void _zVecListRDP(zVecList *list, zVecListCell *tail, zVecListCell *head, double (* metric)(const zVec,const zVec,const zVec,void*), void *util, double tol)
{
  zVecListCell *cp, *cp_farthest = NULL;
  double d, d_max = 0;

  for( cp=zListCellNext(tail); cp!=head; cp=zListCellNext(cp) ){
    if( ( d = metric( cp->data, tail->data, head->data, util ) ) > d_max ){
      d_max = d;
      cp_farthest = cp;
    }
  }
  if( d_max > tol ){
    _zVecListRDP( list, tail, cp_farthest, metric, util, tol );
    _zVecListRDP( list, cp_farthest, head, metric, util, tol );
  } else{
    while( ( cp = zListCellNext(tail) ) != head ){
      zListPurge( list, cp );
      zVecFree( cp->data );
      free( cp );
    }
  }
}

/* Ramer-Douglas-Peucker algorithm. */
void zVecListRDP(zVecList *list, double (* metric)(const zVec,const zVec,const zVec,void*), void *util, double tol)
{
  if( !metric ) metric = _zVecEdgeDistRDP;
  _zVecListRDP( list, zListTail(list), zListHead(list), metric, util, tol );
}

/* scan vectors from a file and creates a list of them. */
zVecList *zVecListFScan(FILE *fp, zVecList *list)
{
  zVecListCell *cell;
  zVec v;

  zListInit( list );
  while( ( v = zVecValueFScan( fp ) ) )
    if( !( cell = zAlloc( zVecListCell, 1 ) ) ){
      ZALLOCERROR();
      zVecFree( v );
      break;
    } else{
      cell->data = v; /* not cloned, but v itself is inserted */
      zListInsertHead( list, cell );
    }
  if( zListIsEmpty( list ) )
    ZRUNWARN( ZM_WARN_VECLIST_EMPTY );
  return list;
}

/* print vectors in a list to a file. */
void zVecListFPrint(FILE *fp, const zVecList *list)
{
  zVecListCell *cp;

  zListForEach( list, cp )
    zVecValueNLFPrint( fp, cp->data );
}

/* ********************************************************** */
/* list of pointers to vectors.
 * ********************************************************** */

/* create a cell of a list of pointers to vectors. */
static zVecAddrListCell *_zVecAddrListCellCreate(zVec v)
{
  zVecAddrListCell *cell;

  if( !( cell = zAlloc( zVecAddrListCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  cell->data = v;
  return cell;
}

/* insert a pointer to a vector to a list at the head. */
zVecAddrListCell *zVecAddrListInsertHead(zVecAddrList *list, zVec v)
{
  zVecAddrListCell *cell;

  if( ( cell = _zVecAddrListCellCreate( v ) ) )
    zListInsertHead( list, cell );
  return cell;
}

/* insert a pointer to a vector to a list at the tail. */
zVecAddrListCell *zVecAddrListInsertTail(zVecAddrList *list, zVec v)
{
  zVecAddrListCell *cell;

  if( ( cell = _zVecAddrListCellCreate( v ) ) )
    zListInsertTail( list, cell );
  return cell;
}

/* destroy a list of pointers to vectors. */
void zVecAddrListDestroy(zVecAddrList *list)
{
  zVecAddrListCell *cell;

  while( !zListIsEmpty( list ) ){
    zListDeleteHead( list, &cell );
    zFree( cell );
  }
}
