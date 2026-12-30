/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_nurbs - NURBS curve.
 */

#ifndef __ZM_NURBS_H__
#define __ZM_NURBS_H__

#include <zm/zm_seq.h>

/*! \struct zBSplineParam
 * \brief B-spline parameter
 *
 * zBSplineParam defines the parameter space of B-spline.
 * It consists of the order of the curve and knots.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zBSplineParam ){
  int order; /*!< \brief order of a curve */
  zVec knot; /*!< \brief knot vector */
  int slice; /*!< \brief number of slices */
};

__BEGIN_DECLS

#define ZM_BSPLINE_DEFAULT_SLICE 32

#define zBSplineParamKnotNum(param)       zVecSizeNC((param)->knot)
#define zBSplineParamKnot(param,i)        zVecElemNC((param)->knot,i)
#define zBSplineParamSetKnot(param,i,v)   ( zBSplineParamKnot(param,i) = (v) )
#define zBSplineParamCPNum(param)         ( zBSplineParamKnotNum(param) - (param)->order - 1 )
#define zBSplineParamKnotS(param)         zBSplineParamKnot( param, (param)->order )
#define zBSplineParamKnotE(param)         zBSplineParamKnot( param, zBSplineParamCPNum(param) )
#define zBSplineParamKnotSlice(param,k)   ( ( zBSplineParamKnotE(param) - zBSplineParamKnotS(param) ) * (k) / ((param)->slice) + zBSplineParamKnotS(param) )
#define zBSplineParamSetSlice(param,s)    ( (param)->slice = (s) )

/*! \brief initialize B-spline parameter. */
#define zBSplineParamInit(param) do{\
  (param)->order = 0;\
  (param)->knot = NULL;\
  (param)->slice = 0;\
} while(0)

/*! \brief allocate B-spline parameter. */
__ZM_EXPORT zBSplineParam *zBSplineParamAlloc(zBSplineParam *param, int order, int nc, int slice);

/*! \brief free B-spline parameters. */
__ZM_EXPORT void zBSplineParamFree(zBSplineParam *param);

/*! \brief copy B-spline parameters. */
__ZM_EXPORT zBSplineParam *zBSplineParamCopy(const zBSplineParam *src, zBSplineParam *dest);

/*! \brief clone B-spline parameters. */
__ZM_EXPORT zBSplineParam *zBSplineParamClone(const zBSplineParam *src, zBSplineParam *dest);

/*! \brief initialize knots of a B-spline parameter. */
__ZM_EXPORT void zBSplineParamKnotInit(zBSplineParam *param);

/*! \brief normalize knot vector of a B-spline parameter. */
__ZM_EXPORT void zBSplineParamKnotNormalize(zBSplineParam *param);

/*! \brief scale knot vector of a B-spline parameter. */
__ZM_EXPORT void zBSplineParamKnotScale(zBSplineParam *param, double knot_s, double knot_e);

/*! \brief find a knot segment that includes the given parameter. */
__ZM_EXPORT int zBSplineParamSeg(const zBSplineParam *param, double t);

/*! \brief basis function of B-spline family. */
__ZM_EXPORT double zBSplineParamBasis(const zBSplineParam *param, double t, int i, int r, int seg);

/*! \brief derivative of the basis function of B-spline family. */
__ZM_EXPORT double zBSplineParamBasisDiff(const zBSplineParam *param, double t, int i, int r, int seg, int diff);

/*! \brief all nonzero basis functions of B-spline family and their derivatives.
 *
 * zBSplineParamBasisAll() computes all the basis functions of a B-spline parameter \a param that can be
 * nonzero at \a t at once, which is faster than to call zBSplineParamBasis() for each of them.
 * For the order p of \a param and the segment s that includes \a t, the value of the (s-p+i)-th basis
 * function is stored in \a basis[i] for i=0, ..., p. Their first-order derivatives are stored in
 * \a diff in the same way unless it is the null pointer. The sizes of \a basis and \a diff have to be
 * p+1.
 * \return
 * zBSplineParamBasisAll() returns the segment s, which is the same with that of zBSplineParamSeg().
 */
__ZM_EXPORT int zBSplineParamBasisAll(const zBSplineParam *param, double t, double *basis, double *diff);

/*! \brief derivatives of all nonzero basis functions of B-spline family with respect to knots.
 *
 * zBSplineParamBasisKnotDiff() computes the derivatives of all the basis functions of a B-spline parameter
 * \a param that can be nonzero at \a t with respect to the knots which affect them. The derivative of the
 * (s-p+j)-th basis function with respect to the (s-p+1+i)-th knot is stored in \a diff[i*(p+1)+j] for
 * i=0,...,2p-1 and j=0,...,p, where s and p are the segment that includes \a t and the order, respectively.
 * The size of \a diff has to be 2p(p+1). The derivatives with respect to the knots at the both ends of the
 * range of \a param are zero, since they are supposed to be fixed.
 * \return
 * zBSplineParamBasisKnotDiff() returns the segment that includes \a t.
 * \sa
 * zBSplineParamBasisAll
 */
__ZM_EXPORT int zBSplineParamBasisKnotDiff(const zBSplineParam *param, double t, double *diff);

/*! \brief insert and delete a knot of a B-spline parameter.
 *
 * zBSplineParamInsertKnot() and zBSplineParamDeleteKnot() insert a knot \a t to a B-spline parameter
 * \a param and delete the \a i th knot from it, respectively, and update an array of the control points
 * \a cp accordingly. They are to implement curves and surfaces. Use zNURBSInsertKnot() and
 * zNURBSDeleteKnot() for curves.
 *
 * \a cp consists of \a num points for each control point along the axis of \a param, namely, \a num is 1
 * for a curve, and the number of control points along the other axis for a surface. Each point consists of
 * \a dim values, which are the coordinates multiplied by the weight and the weight itself at the last.
 * zBSplineParamInsertKnot() requires a vacancy for \a num points at the end of \a cp.
 *
 * See zNURBSInsertKnot() and zNURBSDeleteKnot() for the valid \a t and \a i, and the meaning of \a tol.
 * When the r-th knot is inserted, the control points from the (r-p)-th to the (r-1)-th are updated, where p
 * is the order, and the followings are shifted. When the \a i th knot is deleted, those from the
 * (\a i -p)-th to the (\a i -2)-th are updated, and the followings are shifted.
 * \return
 * zBSplineParamInsertKnot() returns the index of the inserted knot, or -1 if it fails.
 * zBSplineParamDeleteKnot() returns the true value if it succeeds, or the false value otherwise.
 * If they fail, \a param and \a cp are not changed.
 */
__ZM_EXPORT int zBSplineParamInsertKnot(zBSplineParam *param, double t, double *cp, int num, int dim);
__ZM_EXPORT bool zBSplineParamDeleteKnot(zBSplineParam *param, int i, double *cp, int num, int dim, double tol);

__END_DECLS

/*! \struct zNURBSCPCell
 * \brief cell of NURBS containing a control point and weight.
 *
 * zNURBSCPCell is a cell of NURBS that contains a control point
 * and associated weight.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zNURBSCPCell ){
  zVec cp;  /*!< control point */
  double w; /*!< weight */
};

/*! \struct zNURBSCPArray
 * \brief an array of control points for NURBS.
 *
 * zNURBSCPArray is an array of control points for NURBS.
 * It is defined with a macro ZEDA_DEF_ARRAY_CLASS.
 * \sa ZEDA_DEF_ARRAY_CLASS.
 */
ZEDA_DEF_ARRAY_CLASS( zNURBSCPArray, zNURBSCPCell );

/*! \struct zNURBS
 * \brief NURBS curve.
 *
 * zNURBS is a NURBS curve made from a sequence of control
 * points in n-dimensional space.
 *
 * In C++, zNURBS(seq, order) creates a NURBS curve from a sequence \a seq (see zNURBSCreate()), and
 * the destructor destroys it. It throws std::invalid_argument if \a order is not positive or not less
 * than the size of \a seq, and std::bad_alloc if it fails to allocate memory. A curve can be neither
 * copied nor moved. The methods return the same with the corresponding functions and macros, where
 * alloc(), create() and fromZTK() destroy the previous curve, and clone() destroys \a dest in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zNURBS ){
  zBSplineParam param;   /*!< \brief B-spline parameter */
  zNURBSCPArray cparray; /*!< \brief an array of control points */
#ifdef __cplusplus
  zNURBS();
  zNURBS(const zSeq *seq, int order);
  zNURBS(const zNURBS &) = delete;
  zNURBS &operator=(const zNURBS &) = delete;
  ~zNURBS();
  bool alloc(int dim, int size, int order);
  bool create(const zSeq *seq, int order);
  void destroy();
  zNURBS *clone(zNURBS *dest) const;
  int knotNum() const;
  double knot(int i) const;
  void setKnot(int i, double v);
  double knotS() const;
  double knotE() const;
  double knotSlice(int k) const;
  int slice() const;
  void setSlice(int s);
  int cpNum() const;
  double weight(int i) const;
  void setWeight(int i, double v);
  zVec cp(int i) const;
  void knotNormalize();
  void knotScale(double knot_s, double knot_e);
  int insertKnot(double t);
  bool deleteKnot(int i, double tol);
  zVec vec(double t, zVec v) const;
  zVec vecDiff(double t, int diff, zVec v) const;
  double vecNN(const zVec v, zVec nn) const;
  zVec chordLengthParam(const zVecArray *point, zVec t) const;
  int fit(const zVecArray *point, zVec t, int flag, double tol, int iter);
  void knotFPrint(FILE *fp=stdout) const;
  void cpFPrint(FILE *fp=stdout) const;
  zNURBS *fromZTK(ZTK *ztk);
  void fprintZTK(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zNURBSKnotNum(nurbs)       zBSplineParamKnotNum( &(nurbs)->param )
#define zNURBSKnot(nurbs,i)        zBSplineParamKnot( &(nurbs)->param, i )
#define zNURBSSetKnot(nurbs,i,v)   zBSplineParamSetKnot( &(nurbs)->param, i, v )
#define zNURBSKnotS(nurbs)         zBSplineParamKnotS( &(nurbs)->param )
#define zNURBSKnotE(nurbs)         zBSplineParamKnotE( &(nurbs)->param )
#define zNURBSKnotSlice(nurbs,k)   zBSplineParamKnotSlice( &(nurbs)->param, k )
#define zNURBSSlice(nurbs)         (nurbs)->param.slice
#define zNURBSSetSlice(nurbs,s)    zBSplineParamSetSlice( &(nurbs)->param, s )

#define zNURBSCPNum(nurbs)         zArraySize( &(nurbs)->cparray )
#define zNURBSWeight(nurbs,i)      ( zArrayElemNC(&(nurbs)->cparray,i)->w )
#define zNURBSSetWeight(nurbs,i,v) ( zNURBSWeight(nurbs,i) = (v) )
#define zNURBSCP(nurbs,i)          ( zArrayElemNC(&(nurbs)->cparray,i)->cp )

#define ZM_NURBS_DEFAULT_CP_WEIGHT 1.0

/*! \brief initialize a NURBS curve.
 *
 * zNURBSInit() initializes internal parameters of a NURBS curve \a nurbs.
 * \return
 * zNURBSInit() returns the pointer \a nurbs.
 */
__ZM_EXPORT zNURBS *zNURBSInit(zNURBS *nurbs);

/*! \brief allocate a NURBS curve.
 *
 * zNURBSAlloc() allocates a NURBS curve \a nurbs with \a size control points in \a dim -dimensional
 * space. \a order is the order of the curve, which has to be less than \a size.
 * All the control points are initialized to be the zero vectors, and all the weights to be
 * ZM_NURBS_DEFAULT_CP_WEIGHT. The knots are initialized in the same way with zNURBSCreate().
 * \return
 * zNURBSAlloc() returns the true value if it succeeds. If \a order is invalid or it fails to allocate
 * memory, the false value is returned.
 */
__ZM_EXPORT bool zNURBSAlloc(zNURBS *nurbs, int dim, int size, int order);

/*! \brief create a NURBS curve.
 *
 * zNURBSCreate() creates a NURBS curve \a nurbs from a given sequence of control points.
 * \a seq provides the control points.
 * \a order is the order of the curve, which has to be less than the size of \a seq.
 *
 * The knots are initialized as to be a uniform B-spline curve with fixed boundary points.
 * The weights on each control point and the knot vector can be modified later.
 * \return
 * zNURBSCreate() returns the true value if it succeeds to create the NURBS curve. If
 * \a order is larger than the size of \a seq plus one or it fails to allocate internal
 * workspace, the false value is returned.
 */
__ZM_EXPORT bool zNURBSCreate(zNURBS *nurbs, const zSeq *seq, int order);

/*! \brief destroy a NURBS curve.
 *
 * zNURBSDestroy() destroys a NURBS curve \a nurbs.
 */
__ZM_EXPORT void zNURBSDestroy(zNURBS *nurbs);

/*! \brief clone a NURBS curve.
 *
 * zNURBSClone() clones a NURBS curve \a src into another \a dest.
 * \return
 * zNURBSClone() returns the pointer \a dest.
 */
__ZM_EXPORT zNURBS *zNURBSClone(const zNURBS *src, zNURBS *dest);

/*! \brief normalize the knot vector of a NURBS curve.
 *
 * zNURBSKnotNormalize() normalizes the knot vector of a NURBS curve \a nurbs so that it starts from
 * 0 and ends at 1.
 */
#define zNURBSKnotNormalize(nurbs) zBSplineParamKnotNormalize( &(nurbs)->param )

/*! \brief scale the knot vector of a NURBS curve.
 *
 * zNURBSKnotScale() scales the knot vector of a NURBS curve \a nurbs so that it starts
 * from \a knot_s and ends at \a knot_e.
 */
#define zNURBSKnotScale(nurbs,knot_s,knot_e) zBSplineParamKnotScale( &(nurbs)->param, knot_s, knot_e )

/*! \brief insert and delete a knot of a NURBS curve.
 *
 * zNURBSInsertKnot() inserts a knot \a t to a NURBS curve \a nurbs without changing the shape of the
 * curve. The number of control points is increased by one. \a t has to be within the range of the curve, and
 * the multiplicity of the knot must not exceed the order after the insertion.
 *
 * zNURBSDeleteKnot() deletes the \a i th knot from a NURBS curve \a nurbs. The number of control points is
 * decreased by one. Only the knots inside of the ends of the range can be deleted, namely, \a i has to be
 * more than the order and less than the number of control points.
 * The deletion changes the shape of the curve in general. The knot is deleted only if the distance between
 * the points on the original and the resultant curves at any parameter is guaranteed not to exceed \a tol,
 * and all the weights around it are positive. A small positive value for \a tol deletes only redundant knots.
 * Note that the deviations are accumulated when knots are deleted repeatedly.
 * \return
 * zNURBSInsertKnot() returns the index of the inserted knot. If \a t is invalid or it fails to allocate
 * memory, it returns -1.
 * zNURBSDeleteKnot() returns the true value if it deletes the knot. Otherwise, it returns the false value.
 * If they fail, \a nurbs is not changed.
 */
__ZM_EXPORT int zNURBSInsertKnot(zNURBS *nurbs, double t);
__ZM_EXPORT bool zNURBSDeleteKnot(zNURBS *nurbs, int i, double tol);

/*! \brief compute a vector on NURBS curve.
 *
 * zNURBSVec() computes a vector on a NURBS curve \a nurbs with
 * respect to a given parameter \a t. The computed vector is stored
 * where \a v points.
 * \return
 * zNURBSVec() returns a pointer \a v if \a t is valid. Otherwise,
 * the null vector is returned.
 */
__ZM_EXPORT zVec zNURBSVec(const zNURBS *nurbs, double t, zVec v);

/*! \brief find the derivative of a NURBS curve.
 *
 * zNURBSVecDiff() computes the derivative of a NURBS curve \a nurbs
 * at a given parameter \a t and puts it into \a v.
 * \a diff is the order of derivative.
 * \return
 * zNURBSVecDiff() returns a pointer \a v if it succeeds to compute
 * the derivative. If \a diff is invalid or it fails to allocate the
 * internal workspace, the false value is returned.
 */
__ZM_EXPORT zVec zNURBSVecDiff(const zNURBS *nurbs, double t, int diff, zVec v);

/*! \brief nearest neighbor on a NURBS curve.
 *
 * zNURBSVecNN() finds the nearest-neighbor vector on a NURBS curve
 * defined by \a nurbs from a vector \a v. The result is put into
 * \a nn.
 * \return
 * zNURBSVecNN() returns the parameter corresponding to the nearest-
 * neighbor vector found by this function.
 */
__ZM_EXPORT double zNURBSVecNN(const zNURBS *nurbs, const zVec v, zVec nn);

/* for debug */

#define zNURBSKnotFPrint(fp,nurbs) zVecFPrint( fp, (nurbs)->param.knot )

__ZM_EXPORT void zNURBSCPFPrint(FILE *fp, const zNURBS *nurbs);

/* parse ZTK format */

#define ZTK_KEY_ZM_NURBS_KNOT  "knot"
#define ZTK_KEY_ZM_NURBS_SIZE  "size"
#define ZTK_KEY_ZM_NURBS_CP    "cp"
#define ZTK_KEY_ZM_NURBS_SLICE "slice"

/*! \brief read a NURBS from a ZTK format processor.
 *
 * zNURBSFromZTK() creates a NURBS curve \a nurbs from a ZTK format processor \a ztk.
 * It conforms to the following format:
 *  knot: <number of knots> ( <knot values> )
 *  size: <number of control points>
 *  slice: <number of slices>
 *  cp: <control point ID> <weight> <size of vector> ( <components of the control point> )
 *  ...
 * \return
 * zNURBSFromZTK() returns the pointer \a nurbs if it succeeds. Otherwise, it returns the null pointer.
 * \sa
 * zNURBSFPrintZTK
 */
__ZM_EXPORT zNURBS *zNURBSFromZTK(zNURBS *nurbs, ZTK *ztk);

/*! \brief print out a NURBS to a file.
 *
 * zNURBSFPrintZTK() outputs a NURBS curve \a nurbs to the current position of the file stream \a fp
 * in the same format with zNURBSFromZTK().
 * \return
 * zNURBSFPrintZTK() does not return any value.
 * \sa
 * zNURBSFromZTK
 */
__ZM_EXPORT void zNURBSFPrintZTK(FILE *fp, const zNURBS *nurbs);

/*! \struct zBSpline
 * \brief B-spline curve.
 *
 * zB-spline is a B-spline curve made from a sequence of control
 * points in n-dimensional space.
 */
typedef zNURBS zBSpline;

#define zBSplineCreate(bspline,seq,order) zNURBSCreate( bspline, seq, order )
#define zBSplineDestroy(bspline)          zNURBSDestroy( bspline )

#define zBSplineKnotNum(bspline)          zNURBSKnotNum( bspline )
#define zBSplineSetKnot(bspline,i,knot)   zNURBSSetKnot( bspline, i, knot )
#define zBSplineSlice(bspline)            zNURBSSlice( bspline )
#define zBSplineSetSlice(bspline,s)       zNURBSSetSlice( bspline, s )
#define zBSplineKnotSlice(bspline,t)      zNURBSKnotSlice( bspline, t )
#define zBSplineCP(bspline,i)             zNURBSCP( bspline, i )

#define zBSplineInsertKnot(bspline,t)     zNURBSInsertKnot( bspline, t )
#define zBSplineDeleteKnot(bspline,i,tol) zNURBSDeleteKnot( bspline, i, tol )

/* compute a vector on a B-spline curve. */
__ZM_EXPORT zVec zBSplineVec(const zBSpline *bspline, double t, zVec v);
/* compute the derivative a B-spline curve. */
__ZM_EXPORT zVec zBSplineVecDiff(const zBSpline *bspline, double t, int diff, zVec v);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zNURBS::zNURBS(){ zNURBSInit( this ); }
inline zNURBS::zNURBS(const zSeq *seq, int order) : zNURBS(){
  if( order < 1 || zListSize(seq) <= order ) throw std::invalid_argument( "zNURBS: invalid order" );
  if( !zNURBSCreate( this, seq, order ) ) throw std::bad_alloc();
}
inline zNURBS::~zNURBS(){ zNURBSDestroy( this ); }
inline bool zNURBS::alloc(int dim, int size, int order){
  zNURBSDestroy( this );
  return zNURBSAlloc( this, dim, size, order );
}
inline bool zNURBS::create(const zSeq *seq, int order){
  zNURBSDestroy( this );
  return zNURBSCreate( this, seq, order );
}
inline void zNURBS::destroy(){ zNURBSDestroy( this ); }
inline zNURBS *zNURBS::clone(zNURBS *dest) const {
  zNURBSDestroy( dest );
  return zNURBSClone( this, dest );
}
inline int zNURBS::knotNum() const { return zNURBSKnotNum( this ); }
inline double zNURBS::knot(int i) const { return zNURBSKnot( this, i ); }
inline void zNURBS::setKnot(int i, double v){ zNURBSSetKnot( this, i, v ); }
inline double zNURBS::knotS() const { return zNURBSKnotS( this ); }
inline double zNURBS::knotE() const { return zNURBSKnotE( this ); }
inline double zNURBS::knotSlice(int k) const { return zNURBSKnotSlice( this, k ); }
inline int zNURBS::slice() const { return zNURBSSlice( this ); }
inline void zNURBS::setSlice(int s){ zNURBSSetSlice( this, s ); }
inline int zNURBS::cpNum() const { return zNURBSCPNum( this ); }
inline double zNURBS::weight(int i) const { return zNURBSWeight( this, i ); }
inline void zNURBS::setWeight(int i, double v){ zNURBSSetWeight( this, i, v ); }
inline zVec zNURBS::cp(int i) const { return zNURBSCP( this, i ); }
inline void zNURBS::knotNormalize(){ zNURBSKnotNormalize( this ); }
inline void zNURBS::knotScale(double knot_s, double knot_e){ zNURBSKnotScale( this, knot_s, knot_e ); }
inline int zNURBS::insertKnot(double t){ return zNURBSInsertKnot( this, t ); }
inline bool zNURBS::deleteKnot(int i, double tol){ return zNURBSDeleteKnot( this, i, tol ); }
inline zVec zNURBS::vec(double t, zVec v) const { return zNURBSVec( this, t, v ); }
inline zVec zNURBS::vecDiff(double t, int diff, zVec v) const { return zNURBSVecDiff( this, t, diff, v ); }
inline double zNURBS::vecNN(const zVec v, zVec nn) const { return zNURBSVecNN( this, v, nn ); }
inline void zNURBS::knotFPrint(FILE *fp) const { zNURBSKnotFPrint( fp, this ); }
inline void zNURBS::cpFPrint(FILE *fp) const { zNURBSCPFPrint( fp, this ); }
inline zNURBS *zNURBS::fromZTK(ZTK *ztk){
  zNURBSDestroy( this );
  return zNURBSFromZTK( this, ztk );
}
inline void zNURBS::fprintZTK(FILE *fp) const { zNURBSFPrintZTK( fp, this ); }
#endif /* __cplusplus */

#include <zm/zm_nurbs_fit.h>    /* fitting of NURBS curve */

#endif /* __ZM_NURBS_H__ */
