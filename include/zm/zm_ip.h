/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_ip.h
 * \brief interpolation.
 * \author Zhidao
 */

#ifndef __ZM_IP_H__
#define __ZM_IP_H__

#include <zm/zm_seq.h>
#include <zm/zm_le_gen.h>

ZDEF_STRUCT( __ZM_CLASS_EXPORT, zIPKnotCell ){
  double t;     /*!< time stamp */
  zSeqCell *cp; /*!< a pointer to the corresponding sequence cell */
};

ZEDA_DEF_ARRAY_CLASS( zIPKnotArray, zIPKnotCell );

/*! \struct zIPData
 * \brief data of an interpolator.
 *
 * zIPData has a sequence of point vectors to be interpolated.
 * The time of the i-th point of an interpolator is the sum of the time intervals (dt) of the first to
 * the i-th cells of a sequence, i.e., the interval of the first cell is the time of the first point.
 * The intervals of the second and later cells have to be positive.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zIPData ){
  const zSeq *seq;   /*!< sequence to be interpolated */
  /*! \cond */
  zIPKnotArray knot; /* an array of time stamps and sequence cells */
  zVecArray va;      /* workspace */
  /*! \endcond */
};

#define zIPDataSize(dat)         zListSize((dat)->seq)
#define zIPDataKnot(dat,i)       zArrayElemNC(&(dat)->knot,i)
#define zIPDataTime(dat,i)       ( zIPDataKnot(dat,i)->t )
#define zIPDataDeltaTime(dat,i)  ( zIPDataKnot(dat,i)->cp->data.dt )
#define zIPDataSecVec(dat,i)     ( zIPDataKnot(dat,i)->cp->data.v )
#define zIPDataSecVal(dat,i,j)   zVecElemNC( zIPDataSecVec(dat,i), j )

/*! \brief initialize data of an interpolator. */
#define zIPDataInit(dat) do{ \
  zArrayInit( &(dat)->knot ); \
  zArrayInit( &(dat)->va ); \
  (dat)->seq = NULL; \
} while(0)

__BEGIN_DECLS

/* allocate and free the internal workspace of an interpolator. */
__ZM_EXPORT bool zIPDataAlloc(zIPData *dat, const zSeq *seq);
/* check if the number of points is at least size, and free the workspace if not. */
__ZM_EXPORT bool zIPDataCheckSize(zIPData *dat, int size);
__ZM_EXPORT void zIPDataFree(zIPData *dat);

/* get segment of a sequence to be interpolated.
 *
 * zIPDataSeg() finds the segment which includes the given point corresponding to \a t in an
 * interpolation data \a dat.
 * \return
 * zIPDataSeg() returns an integer value \a i when t_i <= t < t_i+1.
 */
__ZM_EXPORT int zIPDataSeg(const zIPData *dat, double t);

__END_DECLS

ZDECL_STRUCT( zIP );

/*! \struct zIPCom
 * \brief common methods of an interpolator.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zIPCom ){
  const char *typestr; /*!< \brief identifier of the method */
  bool (*create)(zIP*,const zSeq*);
  zVec (*vec)(const zIPData*,double,zVec);
  zVec (*vel)(const zIPData*,double,zVec);
  zVec (*acc)(const zIPData*,double,zVec);
  zVec (*sec_vel)(const zIPData*,int,zVec);
  zVec (*sec_acc)(const zIPData*,int,zVec);
};

/*! \struct zIP
 * \brief interpolator.
 *
 * In C++, zIP() initializes an interpolator. queryAssign(str), create(seq) and queryCreate(seq, str)
 * work in the same way with zIPQueryAssign(), zIPCreate() and zIPQueryCreate(), respectively, and
 * typestr() is the identifier of the assigned method, or the null pointer if no method is assigned.
 */
ZDEF_DECLED_STRUCT( __ZM_CLASS_EXPORT, zIP ){
  zIPData dat;
  const zIPCom *com;
#ifdef __cplusplus
  zIP();
  zIP(const zIP &) = delete;
  zIP &operator=(const zIP &) = delete;
  ~zIP();
  zIP *queryAssign(const char *str);
  const char *typestr() const;
  bool create(const zSeq &seq);
  zIP *queryCreate(const zSeq &seq, const char *str);
  int size() const;
  zIPKnotCell *knot(int i) const;
  double time(int i) const;
  double deltaTime(int i) const;
  zVec secVec(int i) const;
  double secVal(int i, int j) const;
  zVec secVel(int i, zVec v) const;
  zVec secAcc(int i, zVec v) const;
  zVec vec(double t, zVec v) const;
  zVec vel(double t, zVec v) const;
  zVec acc(double t, zVec v) const;
  void destroy();
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zIPSize(ip)        zIPDataSize( &(ip)->dat )
#define zIPKnot(ip,i)      zIPDataKnot( &(ip)->dat, i )
#define zIPTime(ip,i)      zIPDataTime( &(ip)->dat, i )
#define zIPDeltaTime(ip,i) zIPDataDeltaTime( &(ip)->dat, i )
#define zIPSecVec(ip,i)    zIPDataSecVec( &(ip)->dat, i )
#define zIPSecVal(ip,i,j)  zIPDataSecVal( &(ip)->dat, i, j )

/*! \brief interpolation values.
 *
 * \return
 * zIPVal() returns the value at time \a t by an interpolator \a ip.
 *
 * zIPVel() and zIPAcc() return velocity and acceleration, i.e., the first and second order derivatives,
 * respectively, of the interpolator \a ip at time \a t.
 *
 * zIPSecVal() returns the \a i th section value of the interpolator \a ip.
 *
 * zIPSecVel() and zIPSecAcc() return velocity and acceleration at the \a i th section of \a ip.
 * \notes
 * An interpolation method and a series of points to be interpolated have to be assigned to \a ip
 * in advance. If not, anything might happen.
 */
#define zIPVec(ip,t,v)    (ip)->com->vec( &(ip)->dat, (t), (v) )
#define zIPVel(ip,t,v)    (ip)->com->vel( &(ip)->dat, (t), (v) )
#define zIPAcc(ip,t,v)    (ip)->com->acc( &(ip)->dat, (t), (v) )
#define zIPSecVel(ip,i,v) (ip)->com->sec_vel( &(ip)->dat, (i), (v) )
#define zIPSecAcc(ip,i,v) (ip)->com->sec_acc( &(ip)->dat, (i), (v) )

/*! \brief destroy an interpolator.
 *
 * zIPDestroy() frees the internal workspace of an interpolator \a ip. It can be called after
 * any of zIPCreate*() functions, regardless of whether it succeeded, and also repeatedly.
 */
#define zIPDestroy(ip) zIPDataFree( &(ip)->dat )

/*! \brief initialize an interpolator.
 *
 * zIPInit() initializes an interpolator \a ip, where no method is assigned.
 */
#define zIPInit(ip) do{ \
  zIPDataInit( &(ip)->dat ); \
  (ip)->com = NULL; \
} while(0)

/*! \brief assign a method to an interpolator and create it.
 *
 * zIPQueryAssign() assigns a method of interpolation identified by a string \a str to an interpolator
 * \a ip. The identifiers of the available methods are listed below.
 *  "linear", "lagrange", "chebyshev", "spline", "pchip", "akima", "modified_akima"
 * See zIPCreateLinear(), zIPCreateLagrange(), zIPCreateChebyshev(), zIPCreateSpline(),
 * zIPCreatePCHIP(), zIPCreateAkima() and zIPCreateModifiedAkima() for the methods.
 *
 * zIPCreate() creates an interpolator \a ip of a sequence of points \a seq by the method assigned
 * by zIPQueryAssign(). "spline" is for the spline interpolator with free edges at both endpoints.
 * Once a method is assigned, \a ip can be created again after zIPDestroy().
 *
 * zIPQueryCreate() assigns a method identified by \a str to \a ip, and creates it of \a seq, namely,
 * it is equivalent to zIPQueryAssign() followed by zIPCreate().
 * \return
 * zIPQueryAssign() returns a pointer \a ip, or the null pointer if \a str is not an identifier of
 * an available method.
 * zIPCreate() returns the true value if it succeeds to create the interpolator. If no method is
 * assigned to \a ip, or it fails to create the interpolator, the false value is returned.
 * zIPQueryCreate() returns a pointer \a ip if it succeeds, or the null pointer otherwise.
 * \sa
 * zIPInit
 */
__ZM_EXPORT zIP *zIPQueryAssign(zIP *ip, const char *str);
__ZM_EXPORT bool zIPCreate(zIP *ip, const zSeq *seq);
__ZM_EXPORT zIP *zIPQueryCreate(zIP *ip, const zSeq *seq, const char *str);

__END_DECLS

#include <zm/zm_ip_lin.h>       /* "linear": linear interpolation */
#include <zm/zm_ip_lagrange.h>  /* "lagrange": Lagrange's interpolation */
#include <zm/zm_ip_chebyshev.h> /* "chebyshev": Chebyshev's interpolation */
#include <zm/zm_ip_spline.h>    /* "spline": spline interpolation
                                   "pchip": Piecewise Cubic Hermite Interporating Polynomial */
#include <zm/zm_ip_akima.h>     /* "akima": Akima's interpolation
                                   "modified_akima": modified Akima's interpolation */

__BEGIN_DECLS

/* add the handle to the following list when you create a new method. */
#define ZM_IP_COM_ARRAY \
  const zIPCom *_zm_ip_com[] = { \
    &zm_ip_com_linear, &zm_ip_com_lagrange, &zm_ip_com_chebyshev, \
    &zm_ip_com_spline, &zm_ip_com_pchip, \
    &zm_ip_com_akima, &zm_ip_com_modified_akima, \
    NULL, \
  }

/* find the methods of an interpolator identified by a string. This is for internal use. */
__ZM_EXPORT const zIPCom *_zIPComFind(const char *str);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zIP::zIP(){ zIPInit( this ); }
inline zIP::~zIP(){ zIPDestroy( this ); }
inline zIP *zIP::queryAssign(const char *str){ return zIPQueryAssign( this, str ); }
inline const char *zIP::typestr() const { return com ? com->typestr : NULL; }
inline bool zIP::create(const zSeq &seq){ return zIPCreate( this, &seq ); }
inline zIP *zIP::queryCreate(const zSeq &seq, const char *str){ return zIPQueryCreate( this, &seq, str ); }
inline int zIP::size() const{ return zIPSize( this ); }
inline zIPKnotCell *zIP::knot(int i) const{ return zIPKnot( this, i ); }
inline double zIP::time(int i) const{ return zIPTime( this, i ); }
inline double zIP::deltaTime(int i) const{ return zIPDeltaTime( this, i ); }
inline zVec zIP::secVec(int i) const{ return zIPSecVec( this, i ); }
inline double zIP::secVal(int i, int j) const{ return zIPSecVal( this, i, j ); }
inline zVec zIP::secVel(int i, zVec v) const{ return zIPSecVel( this, i, v ); }
inline zVec zIP::secAcc(int i, zVec v) const{ return zIPSecAcc( this, i, v ); }
inline zVec zIP::vec(double t, zVec v) const{ return zIPVec( this, t, v ); }
inline zVec zIP::vel(double t, zVec v) const{ return zIPVel( this, t, v ); }
inline zVec zIP::acc(double t, zVec v) const{ return zIPAcc( this, t, v ); }
inline void zIP::destroy(){ zIPDestroy( this ); }
#endif /* __cplusplus */

/* The following methods are not associated with zIP. */

#include <zm/zm_ip_pex.h>       /* polynomial curve */
#include <zm/zm_ip_clothoid.h>  /* clothoid curve interpolation */
#include <zm/zm_ip_trvelprof.h> /* trapezoidal velocity profiler */

#endif /* __ZM_IP_H__ */
