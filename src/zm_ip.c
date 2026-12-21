/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip - interpolation.
 */

#include <zm/zm_ip.h>

/* assign a sequence to an interpolator and allocate the internal workspace. */
bool zIPDataAlloc(zIPData *dat, const zSeq *seq)
{
  zSeqCell *cp;
  zIPKnotCell *kp;
  double t = 0;
  int i = 0;

  zIPDataInit( dat );
  if( zListIsEmpty(seq) ){
    ZRUNERROR( ZM_ERR_SEQ_EMPTY );
    return false;
  }
  zListForEachRew( seq, cp ){
    if( i > 0 && !( cp->data.dt > 0 ) ){ /* time intervals except the first one have to be positive */
      ZRUNERROR( ZM_ERR_IP_NONPOSITIVE_DT, cp->data.dt, i );
      return false;
    }
    i++;
  }
  zArrayAlloc( &dat->knot, zIPKnotCell, zListSize(seq) );
  if( zArraySize(&dat->knot) == 0 ) return false;
  if( !zVecArrayAlloc( &dat->va, zVecSize(zListHead(seq)->data.v), zListSize(seq) ) ){
    ZALLOCERROR();
    zIPDataFree( dat );
    return false;
  }
  dat->seq = seq;
  i = 0;
  zListForEachRew( dat->seq, cp ){
    kp = zIPDataKnot(dat,i++);
    kp->t = ( t += cp->data.dt );
    kp->cp = cp;
  }
  return true;
}

/* check if the number of points of an interpolator is enough, and free the workspace if not. */
bool zIPDataCheckSize(zIPData *dat, int size)
{
  if( zIPDataSize(dat) < size ){
    ZRUNERROR( ZM_ERR_IP_TOOFEWPOINTS, zIPDataSize(dat), size );
    zIPDataFree( dat );
    return false;
  }
  return true;
}

/* free the internal workspace of an interpolator. */
void zIPDataFree(zIPData *dat)
{
  zArrayFree( &dat->knot );
  zVecArrayFree( &dat->va );
  dat->seq = NULL;
}

/* find a segment in which the absessi is included. */
int zIPDataSeg(const zIPData *dat, double t)
{
  int i, j, k;

  for( i=0, j=zIPDataSize(dat)-1; ; ){
    if( ( k = ( i + j ) / 2 ) == i ) break;
    if( zIPDataTime(dat,k) > t ) j = k;
    else i = k;
  }
  return i;
}

/* find the methods of an interpolator identified by a string. */
const zIPCom *_zIPComFind(const char *str)
{
  ZM_IP_COM_ARRAY;
  int k;

  for( k=0; _zm_ip_com[k]; k++ )
    if( strcmp( _zm_ip_com[k]->typestr, str ) == 0 ) return _zm_ip_com[k];
  return NULL;
}

/* assign a method to an interpolator by referring a string. */
zIP *zIPQueryAssign(zIP *ip, const char *str)
{
  if( !( ip->com = _zIPComFind( str ) ) ){
    ZRUNERROR( ZM_ERR_IP_UNKNOWN_METHOD, str );
    return NULL;
  }
  return ip;
}

/* create an interpolator by the assigned method. */
bool zIPCreate(zIP *ip, const zSeq *seq)
{
  if( !ip->com ){
    ZRUNERROR( ZM_ERR_IP_NO_METHOD );
    return false;
  }
  return ip->com->create( ip, seq );
}

/* assign a method to an interpolator by referring a string and create it. */
zIP *zIPQueryCreate(zIP *ip, const zSeq *seq, const char *str)
{
  return zIPQueryAssign( ip, str ) && zIPCreate( ip, seq ) ? ip : NULL;
}
