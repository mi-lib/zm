/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ip_akima - interpolation: Akima's interpolation (1970).
 */

#include <zm/zm_ip.h>

/* vector on Akima interpolation */
static zVec _zIPVecAkima(const zIPData *dat, double t, zVec v)
{
  int i;
  double d, dt, d2, dt2;

  i = zIPDataSeg( dat, t );
  d2 = zSqr( ( d = zIPDataDeltaTime(dat,i+1) ) );
  dt2 = zSqr( ( dt = t - zIPDataTime(dat,i) ) );
  zVecSubNC( zIPDataSecVec(dat,i+1), zIPDataSecVec(dat,i), v );
  zVecMulDRC( v, dt2*(3-2*dt/d)/d2 );
  zVecCatNCDRC( v, dt*(1-2*dt/d+dt2/d2), *zArrayElem(&dat->va,i) );
  zVecCatNCDRC( v, dt2*(dt/d-1)/d, *zArrayElem(&dat->va,i+1) );
  return zVecAddNCDRC( v, zIPDataSecVec(dat,i) );
}

/* velocity on Akima interpolation */
static zVec _zIPVelAkima(const zIPData *dat, double t, zVec v)
{
  int i;
  double d, dt;

  i = zIPDataSeg( dat, t );
  d = zIPDataDeltaTime(dat,i+1);
  dt = ( t - zIPDataTime(dat,i) ) / d;
  zVecSubNC( zIPDataSecVec(dat,i+1), zIPDataSecVec(dat,i), v );
  zVecMulDRC( v, 6*dt*(1-dt)/d );
  zVecCatNCDRC( v, 1-4*dt+3*_zSqr(dt), *zArrayElem(&dat->va,i) );
  zVecCatNCDRC( v, dt*(3*dt-2), *zArrayElem(&dat->va,i+1) );
  return v;
}

/* acceleration on Akima interpolation */
static zVec _zIPAccAkima(const zIPData *dat, double t, zVec v)
{
  int i;
  double d, dt, d2;

  i = zIPDataSeg( dat, t );
  d2 = zSqr( ( d = zIPDataDeltaTime(dat,i+1) ) );
  dt = t - zIPDataTime(dat,i);
  zVecSubNC( zIPDataSecVec(dat,i+1), zIPDataSecVec(dat,i), v );
  zVecMulDRC( v, 6*(1-2/d*dt)/d2 );
  zVecCatNCDRC( v, 6/d2*dt-4/d, *zArrayElem(&dat->va,i) );
  zVecCatNCDRC( v, 6/d2*dt-2/d, *zArrayElem(&dat->va,i+1) );
  return v;
}

/* velocity at a section on Akima interpolation */
static zVec _zIPSecVelAkima(const zIPData *dat, int i, zVec v)
{
  if( i < 0 || i >= zIPDataSize(dat) ) return zVecZero( v );
  return zVecCopyNC( *zArrayElem(&dat->va,i), v );
}

/* acceleration at a section on Akima interpolation */
static zVec _zIPSecAccAkima(const zIPData *dat, int i, zVec v)
{
  double d;
  zVec a;

  if( i < 0 || i >= zIPDataSize(dat) ) return zVecZero( v );
  if( i < zIPDataSize(dat)-1 ){ /* acceleration at the beginning of the following segment */
    d = zIPDataDeltaTime(dat,i+1);
    zVecSubNC( zIPDataSecVec(dat,i+1), zIPDataSecVec(dat,i), v );
    zVecMulNCDRC( v, 6/_zSqr(d) );
    zVecCatNCDRC( v,-4/d, *zArrayElem(&dat->va,i) );
    zVecCatNCDRC( v,-2/d, *zArrayElem(&dat->va,i+1) );
    if( i == 0 ) return v;
  }
  if( !( a = zVecAlloc( zVecSizeNC(v) ) ) ) return NULL;
  /* acceleration at the end of the preceding segment */
  d = zIPDataDeltaTime(dat,i);
  zVecSubNC( zIPDataSecVec(dat,i), zIPDataSecVec(dat,i-1), a );
  zVecMulNCDRC( a, -6/_zSqr(d) );
  zVecCatNCDRC( a, 2/d, *zArrayElem(&dat->va,i-1) );
  zVecCatNCDRC( a, 4/d, *zArrayElem(&dat->va,i) );
  if( i == zIPDataSize(dat)-1 )
    zVecCopyNC( a, v );
  else{ /* average of the accelerations at the both sides */
    zVecAddNCDRC( v, a );
    zVecMulNCDRC( v, 0.5 );
  }
  zVecFree( a );
  return v;
}

/* create an Akima/modified-Akima interpolator */
static bool _zIPCreateAkima(zIP *ip, const zSeq *seq, double (* akima_weight)(zVec,int), const zIPCom *com)
{
  int i, j, n;
  zVec m;
  double dm1, dm2;

  if( !zIPDataAlloc( &ip->dat, seq ) || !zIPDataCheckSize( &ip->dat, 3 ) ) return false;
  n = zIPSize(ip);
  if( !( m = zVecAlloc( n+3 ) ) ){
    ZALLOCERROR();
    zIPDataFree( &ip->dat );
    return false;
  }
  for( i=0; i<zVecSizeNC(zListHead(seq)->data.v); i++ ){
    for( j=2; j<=n; j++ )
      zVecSetElemNC( m, j,
        ( zIPSecVal(ip,j-1,i)-zIPSecVal(ip,j-2,i) ) / zIPDeltaTime(ip,j-1) );
    zVecSetElemNC( m,   0, 3*zVecElem(m,2)-2*zVecElem(m,3) );
    zVecSetElemNC( m,   1, 2*zVecElem(m,2)-  zVecElem(m,3) );
    zVecSetElemNC( m, n+1, 2*zVecElem(m,n)-  zVecElem(m,n-1) );
    zVecSetElemNC( m, n+2, 3*zVecElem(m,n)-2*zVecElem(m,n-1) );
    for( j=0; j<n; j++ ){
      dm1 = akima_weight( m, j );
      dm2 = akima_weight( m, j+2 );
      zVecArrayElem(&ip->dat.va,j,i) = zIsTiny(dm1) && zIsTiny(dm2) ?
        0.5*(zVecElem(m,j+1)+zVecElem(m,j+2)) : ( dm2*zVecElem(m,j+1) + dm1*zVecElem(m,j+2) ) / ( dm1 + dm2 );
    }
  }
  zVecFree( m );

  ip->com = com;
  return true;
}

/* weight function for Akima interpolator. */
static double _zIPAkimaWeight(zVec m, int j)
{
  return fabs( zVecElem(m,j+1) - zVecElem(m,j) );
}

/* weight function for modified Akima interpolator. */
static double _zIPModifiedAkimaWeight(zVec m, int j)
{
  return fabs( zVecElem(m,j+1) - zVecElem(m,j) ) + 0.5 * fabs( zVecElem(m,j+1) + zVecElem(m,j) );
}

/* create an Akima interpolator */
bool zIPCreateAkima(zIP *ip, const zSeq *seq)
{
  return _zIPCreateAkima( ip, seq, _zIPAkimaWeight, &zm_ip_com_akima );
}

/* create a modified Akima interpolator */
bool zIPCreateModifiedAkima(zIP *ip, const zSeq *seq)
{
  return _zIPCreateAkima( ip, seq, _zIPModifiedAkimaWeight, &zm_ip_com_modified_akima );
}

/* methods */
const zIPCom zm_ip_com_akima = {
  "akima",
  zIPCreateAkima,
  _zIPVecAkima,
  _zIPVelAkima,
  _zIPAccAkima,
  _zIPSecVelAkima,
  _zIPSecAccAkima,
};

const zIPCom zm_ip_com_modified_akima = {
  "modified_akima",
  zIPCreateModifiedAkima,
  _zIPVecAkima,
  _zIPVelAkima,
  _zIPAccAkima,
  _zIPSecVelAkima,
  _zIPSecAccAkima,
};
