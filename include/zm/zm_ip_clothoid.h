/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_ip_clothoid.h
 * \brief interpolation: clothoid curve interpolation.
 * \author Zhidao
 */

#ifndef __ZM_IP_CLOTHOID_H__
#define __ZM_IP_CLOTHOID_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zClothoid
 * \brief clothoid curve interpolator.
 *
 * In C++, zClothoid(x0, y0, f0, x1, y1, f1) creates a segment of clothoid curve (see
 * zClothoidCreateSegment()). createSegment() and xy() return the same with the corresponding functions.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zClothoid ){
  double x0, y0; /*!< \brief initial point */
  double f0, f1; /*!< \brief initial and terminal angle */
  double fc;     /*!< \brief curvature */
  double fs;     /*!< \brief shrinkage */
  double _h;     /*!< \brief length of segment */
#ifdef __cplusplus
  zClothoid() : x0{0}, y0{0}, f0{0}, f1{0}, fc{0}, fs{0}, _h{0} {}
  zClothoid(double _x0, double _y0, double _f0, double _x1, double _y1, double _f1) : zClothoid() { createSegment( _x0, _y0, _f0, _x1, _y1, _f1 ); }
  zClothoid *createSegment(double _x0, double _y0, double _f0, double _x1, double _y1, double _f1);
  bool xy(double s, double *x, double *y) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief create a segment of clothoid curve.
 *
 * zClothoidCreateSegment() creates a segment of clothoid curve \a cl that
 * connects (\a x0, \a y0) and (\a x1, \a y1) with the initial and terminal
 * angles \a f0 and \a f1, respectively.
 * \return
 * zClothoidCreateSegment() returns a pointer \a cl.
 */
__ZM_EXPORT zClothoid *zClothoidCreateSegment(zClothoid *cl, double x0, double y0, double f0, double x1, double y1, double f1);

/*! \brief x-y values of a clothoid curve.
 *
 * zClothoidXY() finds a coordinate on a clothoid curve segment \a cl at
 * a parameter \a s. The result is stored into (\a x, \a y).
 * \return
 * zClothoidXY() returns the true value if it succeeds to compute the values.
 * Otherwise, the false value is returned.
 */
__ZM_EXPORT bool zClothoidXY(const zClothoid *cl, double s, double *x, double *y);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zClothoid *zClothoid::createSegment(double _x0, double _y0, double _f0, double _x1, double _y1, double _f1){
  return zClothoidCreateSegment( this, _x0, _y0, _f0, _x1, _y1, _f1 );
}
inline bool zClothoid::xy(double s, double *x, double *y) const { return zClothoidXY( this, s, x, y ); }
#endif /* __cplusplus */

#endif /* __ZM_IP_CLOTHOID_H__ */
