/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_lin - interpolation: linear interpolation.
 */

#include <zm/zm_ip.h>

/* value on linear interpolation */
static zVec _zIPVecLinear(const zIPData *dat, double t, zVec v)
{
  int i;

  i = zIPDataSeg( dat, t );
  return zVecCatNC( zIPDataSecVec(dat,i), t - zIPDataTime(dat,i), *zArrayElem(&dat->va,i), v );
}

/* velocity at section on linear interpolation */
static zVec _zIPSecVelLinear(const zIPData *dat, int i, zVec v)
{
  if( i < 0 || i >= zIPDataSize(dat) ) return zVecZero( v );
  /* the velocity of the following segment, or that of the preceding segment at the last point */
  return zVecCopyNC( *zArrayElem(&dat->va,i+1<zIPDataSize(dat)?i:i-1), v );
}

/* acceleration at section on linear interpolation */
static zVec _zIPSecAccLinear(const zIPData *dat, int i, zVec v)
{
  int j;
  double s1, s2;

  if( i <= 0 || i + 1 >= zIPDataSize(dat) ) return zVecZero(v);
  for( j=0; j<zVecSizeNC(v); j++ ){
    s1 = zVecArrayElem(&dat->va,i-1,j);
    s2 = zVecArrayElem(&dat->va,i,j);
    /* the difference of slopes relatively smaller than zTOL is regarded as rounding errors */
    zVecSetElemNC( v, j, zIsTol( s2 - s1, zTOL*( fabs(s1) + fabs(s2) ) ) ? 0 :
      ( s2 > s1 ? HUGE_VAL : -HUGE_VAL ) );
  }
  return v;
}

/* velocity on linear interpolation */
static zVec _zIPVelLinear(const zIPData *dat, double t, zVec v)
{
  return _zIPSecVelLinear( dat, zIPDataSeg(dat,t), v );
}

/* acceleration on linear interpolation */
static zVec _zIPAccLinear(const zIPData *dat, double t, zVec v)
{
  int i;
  double tol;

  /* tolerance relative to the whole time span */
  tol = zTOL * fabs( zIPDataTime(dat,zIPDataSize(dat)-1) - zIPDataTime(dat,0) );
  i = zIPDataSeg( dat, t );
  if( i + 1 < zIPDataSize(dat) && zIsTol( zIPDataTime(dat,i+1) - t, tol ) )
    return _zIPSecAccLinear( dat, i+1, v );
  return zIsTol( zIPDataTime(dat,i) - t, tol ) ? _zIPSecAccLinear( dat, i, v ) : zVecZero( v );
}

/* create linear interpolator */
bool zIPCreateLinear(zIP *ip, const zSeq *seq)
{
  int i;

  if( !zIPDataAlloc( &ip->dat, seq ) ) return false;
  for( i=1; i<zIPSize(ip); i++ ){
    zVecSubNC( zIPSecVec(ip,i), zIPSecVec(ip,i-1), *zArrayElem(&ip->dat.va,i-1) );
    zVecDivDRC( *zArrayElem(&ip->dat.va,i-1), zIPDeltaTime(ip,i) );
  }
  ip->com = &zm_ip_com_linear;
  return true;
}

/* methods */
const zIPCom zm_ip_com_linear = {
  "linear",
  zIPCreateLinear,
  _zIPVecLinear,
  _zIPVelLinear,
  _zIPAccLinear,
  _zIPSecVelLinear,
  _zIPSecAccLinear,
};
