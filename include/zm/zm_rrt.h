/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_rrt.h
 * \brief Rapidly-explored Random Tree algorithm and its family.
 * \author Zhidao
 */

#ifndef __ZM_RRT_H__
#define __ZM_RRT_H__

#include <zm/zm_vec.h>

/* ********************************************************** */
/*! \defgroup RRT
 * \{ *//* ************************************************** */

/*! \struct zRRTNode
 * \brief RRT node class to construct open tree.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zRRTNode ){
  zVec v;            /*!< a point vector */
  double cost_edge;  /*!< edge cost to the parent */
  double cost_total; /*!< total cost */
  zRRTNode *parent;  /*!< pointer to the parent node */
  zRRTNode *child;   /*!< pointer to the first child node */
  zRRTNode *sibling; /*!< pointer to the next sibling node */
};

/*! \struct zRRTList
 * \brief RRT node list.
 */
ZEDA_DEF_LIST_CLASS( zRRTList, zRRTListCell, zRRTNode );

/*! \struct zRRT
 * \brief data structure for RRT family.
 *
 * In C++, zRRT(min, max, eps, distance, extend, chk_collision, chk_goal) initializes the data structure
 * (see zRRTInit()), and the destructor destroys the trees. It throws std::invalid_argument if \a min or
 * \a max is the null pointer, their sizes differ, or \a eps is not positive. \a min and \a max are not
 * copied, so that they have to be kept while the data structure is used. The data structure can be
 * neither copied nor moved. The methods return the same with the corresponding functions, where init()
 * destroys the previous trees in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zRRT ){
  zRRTList slist; /*!< RRT from start node */
  zRRTList glist; /*!< RRT from goal node (for RRT-connect) */
  zVec min;       /*!< minimum bound of vectors */
  zVec max;       /*!< maximum bound of vectors */
  double eps;     /*!< delta length for extend-tree operation */

  /*! \cond */
  double (* _distance)(zVec,zVec,void*); /* distance function to define metric */
  zVec (* _extend)(zVec,zVec,double,zVec,void*); /* extension function */
  bool (* _check_collision)(zVec,void*); /* collision-check function */
  bool (* _check_goal)(zVec,void*); /* goal-check function */
  /*! \endcond */
#ifdef __cplusplus
  zRRT() : min{NULL}, max{NULL}, eps{0}, _distance{NULL}, _extend{NULL}, _check_collision{NULL}, _check_goal{NULL} {}
  zRRT(zVec _min, zVec _max, double _eps, double (* distance)(zVec,zVec,void*)=NULL, zVec (* extend)(zVec,zVec,double,zVec,void*)=NULL, bool (* chk_collision)(zVec,void*)=NULL, bool (* chk_goal)(zVec,void*)=NULL);
  zRRT(const zRRT &) = delete;
  zRRT &operator=(const zRRT &) = delete;
  ~zRRT();
  void init(zVec _min, zVec _max, double _eps, double (* distance)(zVec,zVec,void*)=NULL, zVec (* extend)(zVec,zVec,double,zVec,void*)=NULL, bool (* chk_collision)(zVec,void*)=NULL, bool (* chk_goal)(zVec,void*)=NULL);
  void destroy();
  void setDistanceFunc(double (* distance)(zVec,zVec,void*));
  void setExtendFunc(zVec (* extend)(zVec,zVec,double,zVec,void*));
  void setCheckCollisionFunc(bool (* chk_collision)(zVec,void*));
  void setCheckGoalFunc(bool (* chk_goal)(zVec,void*));
  bool findPath(zVec start, int iter, void *util, zVecList *path, double *cost);
  bool findPathOpt(zVec start, int iter, void *util, zVecList *path, double *cost);
  bool findPathDual(zVec start, zVec goal, int iter, void *util, zVecList *path, double *cost);
  bool shortcutPath(void *util, zVecList *path, double *cost);
  bool escape(zVec start, int iter, void *util, zVec goal);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief set the distance function. */
#define zRRTSetDistanceFunc(rrt,f)       ( (rrt)->_distance = (f) )
/*! \brief set the extension function. */
#define zRRTSetExtendFunc(rrt,f)         ( (rrt)->_extend = (f) )
/*! \brief set the collision-check function. */
#define zRRTSetCheckCollisionFunc(rrt,f) ( (rrt)->_check_collision = (f) )
/*! \brief set the goal-check function (for the original RRT). */
#define zRRTSetCheckGoalFunc(rrt,f)      ( (rrt)->_check_goal = (f) )

/*! \brief initialize RRTs.
 *
 * zRRTInit() initializes a data structure \a rrt for RRT family.
 * \a min and \a max are the minimum and the maximum bounds of vectors to be sampled.
 * \a eps is the length of a step to extend trees, which is measured by \a distance. Collision is checked
 * at points on a path, the intervals of which are at most \a eps.
 * \a distance(v1, v2, util) is a function that returns the distance between \a v1 and \a v2.
 * \a extend(v1, v2, eps, v, util) is a function that puts the point reached by going from \a v1 toward
 * \a v2 by a length \a eps into \a v, and returns \a v. It is called with various lengths up to the
 * distance between \a v1 and \a v2.
 * As the metric of the space is defined by \a distance, \a extend must be consistent with it, namely,
 * \a distance( \a v1, \a v, \a util ) = \a eps must be satisfied.
 * \a chk_collision(v, util) is a function that returns the true value if \a v is in collision.
 * \a chk_goal(v, util) is a function that returns the true value if \a v is at the goal.
 * If the null pointers are given for \a distance and \a extend, the Euclidean distance and the straight
 * motion are used. If they are given for \a chk_collision and \a chk_goal, no point is in collision and
 * any point is at the goal, respectively.
 * \return
 * zRRTInit() returns no value.
 */
__ZM_EXPORT void zRRTInit(zRRT *rrt, zVec min, zVec max, double eps, double (* distance)(zVec,zVec,void*), zVec (* extend)(zVec,zVec,double,zVec,void*), bool (* chk_collision)(zVec,void*), bool (* chk_goal)(zVec,void*));
/*! \brief destroy RRTs. */
__ZM_EXPORT void zRRTDestroy(zRRT *rrt);

/*! \brief find a path based on the RRT algorithm.
 *
 * The original paper about the algorithm is:
 *  S. M. LaValle, Rapidly-exploring random trees: A new tool for path planning, TR 98-11, Computer Science
 *  Dept., Iowa State University, October 1998.
 */
__ZM_EXPORT bool zRRTFindPath(zRRT *rrt, zVec start, int iter, void *util, zVecList *path, double *cost);

/*! \brief find the optimum path based on the RRT* algorithm.
 *
 * The original paper about the algorithm is:
 * Sampling-based Algorithms for Optimal Motion Planning. Sertac Karaman and Emilio Frazzoli.
 * arXiv:1105.1186
 */
__ZM_EXPORT bool zRRTFindPathOpt(zRRT *rrt, zVec start, int iter, void *util, zVecList *path, double *cost);

/*! \brief find a path based on the RRT-connect algorithm.
 *
 * The original paper about the algorithm is:
 *  J. J. Kuffner and S. M. LaValle, RRT-connect: An efficient approach to single-query path planning,
 *  in Proceedings IEEE International Conference on Robotics and Automation, pp. 995-1001, 2000.
 */
__ZM_EXPORT bool zRRTFindPathDual(zRRT *rrt, zVec start, zVec goal, int iter, void *util, zVecList *path, double *cost);

/*! \brief a postprocess for RRT family to shortcut a path. */
__ZM_EXPORT bool zRRTShortcutPath(zRRT *rrt, void *util, zVecList *path, double *cost);

/*! \brief RRT-escapement algorithm to find a collision-free point proposed by Y. Shimizu in 2012. */
__ZM_EXPORT bool zRRTEscape(zRRT *rrt, zVec start, int iter, void *util, zVec goal);

/*! \} */

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zRRT::zRRT(zVec _min, zVec _max, double _eps, double (* distance)(zVec,zVec,void*), zVec (* extend)(zVec,zVec,double,zVec,void*), bool (* chk_collision)(zVec,void*), bool (* chk_goal)(zVec,void*)) : zRRT(){
  if( !_min || !_max || !zVecSizeEqual( _min, _max ) ) throw std::invalid_argument( "zRRT: invalid bounds" );
  if( !( _eps > 0 ) ) throw std::invalid_argument( "zRRT: invalid delta length" );
  zRRTInit( this, _min, _max, _eps, distance, extend, chk_collision, chk_goal );
}
inline zRRT::~zRRT(){ zRRTDestroy( this ); }
inline void zRRT::init(zVec _min, zVec _max, double _eps, double (* distance)(zVec,zVec,void*), zVec (* extend)(zVec,zVec,double,zVec,void*), bool (* chk_collision)(zVec,void*), bool (* chk_goal)(zVec,void*)){
  zRRTDestroy( this );
  zRRTInit( this, _min, _max, _eps, distance, extend, chk_collision, chk_goal );
}
inline void zRRT::destroy(){ zRRTDestroy( this ); }
inline void zRRT::setDistanceFunc(double (* distance)(zVec,zVec,void*)){ zRRTSetDistanceFunc( this, distance ); }
inline void zRRT::setExtendFunc(zVec (* extend)(zVec,zVec,double,zVec,void*)){ zRRTSetExtendFunc( this, extend ); }
inline void zRRT::setCheckCollisionFunc(bool (* chk_collision)(zVec,void*)){ zRRTSetCheckCollisionFunc( this, chk_collision ); }
inline void zRRT::setCheckGoalFunc(bool (* chk_goal)(zVec,void*)){ zRRTSetCheckGoalFunc( this, chk_goal ); }
inline bool zRRT::findPath(zVec start, int iter, void *util, zVecList *path, double *cost){ return zRRTFindPath( this, start, iter, util, path, cost ); }
inline bool zRRT::findPathOpt(zVec start, int iter, void *util, zVecList *path, double *cost){ return zRRTFindPathOpt( this, start, iter, util, path, cost ); }
inline bool zRRT::findPathDual(zVec start, zVec goal, int iter, void *util, zVecList *path, double *cost){ return zRRTFindPathDual( this, start, goal, iter, util, path, cost ); }
inline bool zRRT::shortcutPath(void *util, zVecList *path, double *cost){ return zRRTShortcutPath( this, util, path, cost ); }
inline bool zRRT::escape(zVec start, int iter, void *util, zVec goal){ return zRRTEscape( this, start, iter, util, goal ); }
#endif /* __cplusplus */

#endif /* __ZM_RRT_H__ */
