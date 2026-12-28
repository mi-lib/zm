/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_nurbs_fit - fitting of NURBS curve and surface.
 */

#ifndef __ZM_NURBS_FIT_H__
#define __ZM_NURBS_FIT_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zNURBSFitter
 * \brief fitter of a NURBS curve or a NURBS surface to points.
 *
 * zNURBSFitter is a common form of fitting of a NURBS curve and a NURBS surface, which is available to
 * implement fitting of any classes of NURBS. For fitting of zNURBS, zNURBSFit() is easier to use.
 *
 * All the values are stored in one-dimensional arrays. The k-th component of the i-th control point and
 * that of the i-th point are cp[i*dim+k] and point[i*dim+k], respectively. The j-th parameter of the i-th
 * point is t[i*param_num+j]. The control point of a surface at (i,j) is the (i*n+j)-th one, where n is the
 * number of control points along the second axis.
 *
 * param holds copies of the given B-spline parameters.
 *
 * cp_same[i] is the index of a control point which the i-th control point has to coincide with, which has to
 * be not greater than i, and is i for an independent one. The weights of the coincident control points are
 * also the same. The control point, the weight and the flags to fix them of the independent one are referred
 * for all that coincide with it.
 * It is available to close a curve or a surface. If the first control point (or the first row or column of
 * the control points of a surface) coincides with the last one, the both ends are connected without a gap,
 * but not necessarily smoothly. In order to connect them smoothly, make the first p control points, where p
 * is the order, coincide with the last p ones respectively, and set all the knots along the axis, including
 * those out of the range, periodic, e.g. at even intervals. ZM_NURBS_FIT_KNOT does not keep the periodicity
 * of the knots, so that it leaves a slight gap in the latter case.
 *
 * reg_coeff is a non-negative regularization coefficient. It is the weight on the squared sum of the
 * second-order differences of the control points along each axis, which prevents those with few points
 * around from going far away. It is multiplied by the ratio of the number of points to that of the control
 * points, so that its effect hardly depends on them. The regularization is not applied if it is zero, which
 * is the default. About 1.0e-3 is recommended to begin with, e.g. for scattered points. The larger it is,
 * the smoother but the less accurate the result is.
 * The differences are canceled at the knots multiplexed up to the order, so that corners there are kept.
 * They are not evaluated across the ends to coincide, unless they are smoothly connected as the above.
 *
 * In C++, the destructor frees the fitter. The constructor with arguments throws std::invalid_argument if
 * \a dim or \a point_num is not positive, and std::bad_alloc if it fails to allocate memory. A fitter can
 * be neither copied nor moved. The methods return the same with the corresponding functions, where alloc()
 * frees the previous fitter in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zNURBSFitter ){
  int param_num;                 /*!< \brief number of parameters (1 for a curve, 2 for a surface) */
  zBSplineParam param[2];        /*!< \brief B-spline parameters */
  int dim;                       /*!< \brief dimension of points */
  int cp_num;                    /*!< \brief number of control points */
  int point_num;                 /*!< \brief number of points */
  double *cp;                    /*!< \brief control points (cp_num x dim) */
  bool *cp_is_fixed;             /*!< \brief flags to fix control points (cp_num) */
  int *cp_same;                  /*!< \brief indices of the control points to coincide with (cp_num) */
  double *weight;                /*!< \brief weights (cp_num) */
  bool *weight_is_fixed;         /*!< \brief flags to fix weights (cp_num) */
  double reg_coeff;              /*!< \brief regularization coefficient */
  double *point;                 /*!< \brief points to be fitted (point_num x dim) */
  double *t;                     /*!< \brief parameters of the points (point_num x param_num) */
  /*! \cond */
  int _var_num;         /* number of independent control points */
  int *_var;            /* indices of the variables corresponding to the control points (cp_num) */
  int *_var_cp;         /* independent control points corresponding to the variables (cp_num) */
  int _band;            /* bandwidth in terms of control points */
  int _diff_num;        /* number of the second-order differences of the control points */
  int *_diff_cp;        /* indices of the control points of the differences (_diff_num x 3) */
  double *_diff_coef;   /* coefficients of the differences (_diff_num x 3) */
  int _cp_basis_num;    /* number of control points which affect a point */
  int *_cp_index;       /* indices of the control points which affect a point (_cp_basis_num) */
  double *_cp_basis;    /* basis functions of the control points multiplied by the weights (_cp_basis_num) */
  int *_cp_slot;        /* indices of _index corresponding to _cp_index (_cp_basis_num) */
  int _basis_num;       /* number of variables which affect a point */
  bool *_t_is_fixed;    /* flags to fix parameters (point_num x param_num) */
  double *_cp_prev;     /* previous control points */
  double *_weight_prev; /* previous weights */
  double *_t_prev;      /* previous parameters */
  double *_knot_prev[2]; /* previous knots along each axis */
  int _knot_num;        /* number of knots which affect a point */
  int *_knot_index;     /* indices of the variables corresponding to the knots which affect a point (_knot_num) */
  int *_index;          /* indices of the variables which affect a point (_basis_num) */
  double *_basis;       /* rational basis functions (_basis_num) */
  double *_b[2];        /* basis functions along each axis */
  double *_db[2];       /* derivatives of the basis functions along each axis */
  double *_err;         /* error of a point (dim) */
  double *_tan;         /* tangent vectors (param_num x dim) */
  double *_proj;        /* projection matrix to eliminate parameters (dim x dim) */
  double *_arm;         /* control points relative to a point (_basis_num x dim) */
  double *_proj_arm;    /* projection of _arm (_basis_num x dim) */
  double *_knot_diff;   /* derivatives of the basis functions with respect to knots */
  double *_knot_tan;    /* derivatives of a point with respect to knots (_knot_num x dim) */
  double _den;          /* denominator of the rational basis functions */
  /*! \endcond */
#ifdef __cplusplus
  zNURBSFitter();
  zNURBSFitter(const zBSplineParam *param1, const zBSplineParam *param2, int _dim, int _point_num);
  zNURBSFitter(const zNURBSFitter &) = delete;
  zNURBSFitter &operator=(const zNURBSFitter &) = delete;
  ~zNURBSFitter();
  zNURBSFitter *alloc(const zBSplineParam *param1, const zBSplineParam *param2, int _dim, int _point_num);
  void _free();
  double eval();
  int solve(int flag, double tol, int iter);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief variables to be optimized by zNURBSFit() in addition to the control points. */
#define ZM_NURBS_FIT_WEIGHT  0x01 /*!< weights */
#define ZM_NURBS_FIT_PARAM   0x02 /*!< parameters on the curve corresponding to the points */
#define ZM_NURBS_FIT_KNOT    0x04 /*!< interior knots */
#define ZM_NURBS_FIT_ALL     ( ZM_NURBS_FIT_WEIGHT | ZM_NURBS_FIT_PARAM | ZM_NURBS_FIT_KNOT )
/*! \brief constraints for zNURBSFit(). */
#define ZM_NURBS_FIT_FIX_END 0x10 /*!< fix the both ends of the curve on the first and the last points */

/*! \brief default tolerance for termination of zNURBSFit(). */
#define ZM_NURBS_FIT_TOL_DEFAULT ( 1.0e-3 )

/*! \brief parameters on a NURBS curve proportional to the chord length of a sequence of points.
 *
 * zNURBSChordLengthParam() assigns a parameter on a NURBS curve \a nurbs to each of points \a point,
 * so that the first and the last points correspond to the both ends of the curve, and that the intervals
 * of the parameters are proportional to the distances between the adjacent points. The result is put
 * into \a t. If all the points coincide, the parameters are assigned at even intervals.
 * Only the knots of \a nurbs are referred.
 * \return
 * zNURBSChordLengthParam() returns a pointer \a t if it succeeds. If \a point is empty or its size
 * is different from that of \a t, it returns the null pointer.
 */
__ZM_EXPORT zVec zNURBSChordLengthParam(const zNURBS *nurbs, const zVecArray *point, zVec t);

/*! \brief fit a NURBS curve to a sequence of points.
 *
 * zNURBSFit() fits a NURBS curve \a nurbs to a sequence of points \a point, namely, minimizes the sum
 * of the squared distances between the i-th point and the point on \a nurbs at the parameter t_i for all
 * i. \a nurbs has to be allocated by zNURBSAlloc() or others in advance, where the number of control
 * points and the order are not changed.
 *
 * The control points are always optimized. \a flag is zero or a combination of the following values to
 * choose the other variables to be optimized simultaneously:
 *  ZM_NURBS_FIT_WEIGHT for the weights,
 *  ZM_NURBS_FIT_PARAM  for the parameters t_i,
 *  ZM_NURBS_FIT_KNOT   for the interior knots, and
 *  ZM_NURBS_FIT_ALL    for all of them.
 * The variables not chosen are fixed. ZM_NURBS_FIT_PARAM is recommended for the points that represent only
 * a shape, and zero for those associated with parameters such as time. ZM_NURBS_FIT_WEIGHT is effective for
 * accurate points, while the weights are apt to be extremely large or small to fit to noise.
 * ZM_NURBS_FIT_KNOT is effective for points with corners or sharp changes, and is less sensitive to noise
 * than the others. The initial knots are those of
 * \a nurbs, where they are required to be in ascending order. The knots at the both ends of the range are
 * fixed. The interior knots can be multiplexed up to the order of the curve, which forms a corner.
 * If ZM_NURBS_FIT_FIX_END is also combined, the both ends of the curve are fixed on the first and the last
 * points. It requires that the first and the last knots are multiplexed as they are initialized by
 * zNURBSAlloc().
 *
 * \a t is a vector of the parameters t_i, which have to be in the range of the knots. The given values
 * are used as the initial guess if ZM_NURBS_FIT_PARAM is specified, and are replaced by the optimized
 * values. Otherwise, \a t is not modified. The parameters initially at the ends of the range are fixed.
 * If \a t is the null pointer, the parameters are initialized by zNURBSChordLengthParam(), and discarded
 * after fitting.
 *
 * The initial control points are not referred, but are found by the linear least square method. If they are
 * the only variables to be optimized, the iteration is not required.
 * The control points far from any points are placed to connect the others smoothly.
 * The signs of the weights are not changed.
 *
 * The iteration terminates when the relative decrease of the sum of the squared distances becomes not
 * greater than \a tol, or the number of iterations reaches \a iter. If \a tol is zero,
 * ZM_NURBS_FIT_TOL_DEFAULT is used instead. If \a iter is zero, ZM_MAX_ITER_NUM is used instead.
 * A smaller \a tol does not necessarily provide a better curve, since it is apt to fit to noise. About
 * 1.0e-4 is recommended to optimize the weights for accurate points.
 * \return
 * zNURBSFit() returns the number of iterations, which is \a iter if the iteration does not converge. If
 * the sizes of \a point, \a t and the control points mismatch, \a point is empty, a component of \a t is
 * out of range, the ends cannot be fixed, or it fails to allocate memory, it returns -1, where \a nurbs
 * and \a t are not modified.
 * \sa
 * zNURBSAlloc, zNURBSChordLengthParam
 */
__ZM_EXPORT int zNURBSFit(zNURBS *nurbs, const zVecArray *point, zVec t, int flag, double tol, int iter);

/*! \brief pointer to the i-th control point of a NURBS fitter. */
#define zNURBSFitterCP(fitter,i)    ( (fitter)->cp + (i) * (fitter)->dim )
/*! \brief pointer to the i-th point of a NURBS fitter. */
#define zNURBSFitterPoint(fitter,i) ( (fitter)->point + (i) * (fitter)->dim )
/*! \brief pointer to the parameters of the i-th point of a NURBS fitter. */
#define zNURBSFitterParam(fitter,i) ( (fitter)->t + (i) * (fitter)->param_num )

/*! \brief initialize a NURBS fitter. */
__ZM_EXPORT zNURBSFitter *zNURBSFitterInit(zNURBSFitter *fitter);

/*! \brief allocate and free a NURBS fitter.
 *
 * zNURBSFitterAlloc() allocates a NURBS fitter \a fitter to fit a NURBS to \a point_num points in
 * \a dim -dimensional space. \a param1 and \a param2 are the B-spline parameters along the first and the
 * second axes of a surface, which are copied to \a fitter. If \a param2 is the null pointer, the fitter is
 * for a curve.
 * All the weights are initialized to be 1, none of the control points and the weights are fixed, all the
 * control points are independent, and reg_coeff is 0.
 *
 * zNURBSFitterFree() frees \a fitter.
 * \return
 * zNURBSFitterAlloc() returns a pointer \a fitter if it succeeds. If \a dim or \a point_num is not
 * positive, or it fails to allocate memory, it returns the null pointer.
 */
__ZM_EXPORT zNURBSFitter *zNURBSFitterAlloc(zNURBSFitter *fitter, const zBSplineParam *param1, const zBSplineParam *param2, int dim, int point_num);
__ZM_EXPORT void zNURBSFitterFree(zNURBSFitter *fitter);

/*! \brief sum of the squared distances of a NURBS fitter.
 *
 * zNURBSFitterEval() computes the sum of the squared distances between the points and the corresponding
 * points on the curve or the surface of a NURBS fitter \a fitter.
 * The regularization term is not included.
 * \return
 * zNURBSFitterEval() returns the computed value. If a parameter is out of range of the knots, it
 * returns HUGE_VAL.
 */
__ZM_EXPORT double zNURBSFitterEval(zNURBSFitter *fitter);

/*! \brief fit a NURBS curve or a NURBS surface to points by a NURBS fitter.
 *
 * zNURBSFitterSolve() fits a NURBS to points by a NURBS fitter \a fitter. The points, the parameters and
 * the weights have to be set for \a fitter in advance. The control points are not required to be set, except
 * those to be fixed, for which the corresponding components of cp_is_fixed have to be the true value.
 * cp, weight, t and the knots of param of \a fitter are replaced by the solution.
 *
 * \a flag, \a tol and \a iter conform to those of zNURBSFit(), except that ZM_NURBS_FIT_FIX_END is ignored.
 * The parameters initially at the ends of the range are fixed.
 * The knots of a surface are optimized along the both axes. Since a knot affects the whole width of the
 * surface, ridges can be formed only along the parameter axes.
 * \return
 * zNURBSFitterSolve() returns the number of iterations, which is \a iter if the iteration does not
 * converge. If a parameter is out of range, a component of cp_same or reg_coeff is invalid, or it fails
 * to allocate memory, it returns -1.
 * \sa
 * zNURBSFit
 */
__ZM_EXPORT int zNURBSFitterSolve(zNURBSFitter *fitter, int flag, double tol, int iter);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVec zNURBS::chordLengthParam(const zVecArray *point, zVec t) const { return zNURBSChordLengthParam( this, point, t ); }
inline int zNURBS::fit(const zVecArray *point, zVec t, int flag, double tol, int iter){ return zNURBSFit( this, point, t, flag, tol, iter ); }
inline zNURBSFitter::zNURBSFitter(){ zNURBSFitterInit( this ); }
inline zNURBSFitter::zNURBSFitter(const zBSplineParam *param1, const zBSplineParam *param2, int _dim, int _point_num) : zNURBSFitter(){
  if( _dim < 1 || _point_num < 1 ) throw std::invalid_argument( "zNURBSFitter: invalid size" );
  if( !zNURBSFitterAlloc( this, param1, param2, _dim, _point_num ) ) throw std::bad_alloc();
}
inline zNURBSFitter::~zNURBSFitter(){ zNURBSFitterFree( this ); }
inline zNURBSFitter *zNURBSFitter::alloc(const zBSplineParam *param1, const zBSplineParam *param2, int _dim, int _point_num){
  zNURBSFitterFree( this );
  return zNURBSFitterAlloc( this, param1, param2, _dim, _point_num );
}
inline void zNURBSFitter::_free(){ zNURBSFitterFree( this ); }
inline double zNURBSFitter::eval(){ return zNURBSFitterEval( this ); }
inline int zNURBSFitter::solve(int flag, double tol, int iter){ return zNURBSFitterSolve( this, flag, tol, iter ); }
#endif /* __cplusplus */

#endif /* __ZM_NURBS_FIT_H__ */
