/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_list - vector list class.
 */

#ifndef __ZM_VEC_LIST_H__
#define __ZM_VEC_LIST_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zVecList
 * \brief list of vectors.
 *
 * zVecList is a list of vectors, which owns the vectors. Vectors are inserted by zVecListInsertHead()
 * and zVecListInsertTail(), and freed with the list by zVecListDestroy().
 *
 * In C++, the destructor destroys the list by zVecListDestroy(). A list can be moved, but not copied.
 * insertHead(v) and insertTail(v) insert a clone of a vector \a v, and fscan() destroys the current
 * list in advance. A cell taken out by deleteHead(), deleteTail() or purge() has to be freed with
 * its vector by the caller. The methods that would make cells shared or lost, namely, those which
 * initialize a list, insert a cell or splice a list without moving the ownership, are not available.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zVecList, zVecListCell, zVec );
struct zVecList : public _zVecList {
  zVecList() {}
  zVecList(zVecList &&src) noexcept { zListMoveTo( &src, this ); }
  zVecList(const zVecList &) = delete;
  zVecList &operator=(const zVecList &) = delete;
  ~zVecList();
  zVecListCell *insertHead(zVec v);
  zVecListCell *insertTail(zVec v);
  void destroy();
  double nearestNeighbor(const zVec v, zVec *nn) const;
  void rdp(double (* metric)(const zVec,const zVec,const zVec,void*), void *util, double tol);
  zVecList *fscan(FILE *fp=stdin);
  void fprint(FILE *fp=stdout) const;
  /* methods that would make cells shared or lost */
  void init() = delete;
  void insertHead(zVecListCell *) = delete;
  void insertTail(zVecListCell *) = delete;
  void spliceA(_zVecList *) = delete;
  void spliceZ(_zVecList *) = delete;
};
#else
ZEDA_DEF_LIST_CLASS( zVecList, zVecListCell, zVec );
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief insert a vector to a list at the head.
 *
 * zVecListInsertHead() inserts a clone of a given vector \a v to the head
 * of a list \a list.
 * \return
 * zVecListInsertHead() returns a pointer to the newly inserted list cell, if
 * it succeeds. Otherwise, the null pointer is returned.
 */
__ZM_EXPORT zVecListCell *zVecListInsertHead(zVecList *list, zVec v);

/*! \brief insert a vector to a list at the tail.
 *
 * zVecListInsertTail() inserts a clone of a given vector \a v to the tail
 * of a list \a list.
 * \return
 * zVecListInsertTail() returns a pointer to the newly inserted list cell, if
 * it succeeds. Otherwise, the null pointer is returned.
 */
__ZM_EXPORT zVecListCell *zVecListInsertTail(zVecList *list, zVec v);

/*! \brief destroy a vector list.
 *
 * zVecListDestroy() destroys a vector list \a list.
 */
__ZM_EXPORT void zVecListDestroy(zVecList *list);

/*! \brief nearest neighbor cell in a list to a vector.
 *
 * zVecListNN() finds the nearest neighbor to a vector \a v in a list of
 * vectors \a list. The pointer to the nearest neighbor vector is stored in \a nn.
 * \return
 * zVecListNN() returns the distance between \a v and the nearest neighbor.
 */
__ZM_EXPORT double zVecListNN(const zVecList *list, const zVec v, zVec *nn);

/* Ramer-Douglas-Peucker algorithm.
 *
 * zVecListRDP() directly thins-out elements of a list of vectors \a list based on the Ramer-Douglas-Peucker
 * algorithm, where \a metric is a pointer to a metric function that computes the distance from a sample to
 * a baseline edge, \a util is a pointer to utility data to compute the distance, and \a tol is the tolerance.
 * Namely, an element of \a list is thinned-out if the distance from it to the baseline edge that connects
 * adjacent elements is smaller than \a tol.
 * \return
 * zVecListRDP() does not return any value.
 */
__ZM_EXPORT void zVecListRDP(zVecList *list, double (* metric)(const zVec,const zVec,const zVec,void*), void *util, double tol);

/*! \brief scan/print a list of vectors from/to a file.
 *
 * zVecListFScan() scans vectors from a file stream \a fp, and creates
 * a list of them \a list.
 * zVecListScan() scans vectors from the standard input.
 *
 * zVecListFPrint() prints out information about a list of vectors \a list
 * to the current position of a stream \a fp.
 * zVecListPrint() prints a list \a list out to the standard output.
 * \return
 * zVecListFScan() and zVecListScan() return a pointer \a list if they
 * succeed. Otherwise, the null pointer is returned.
 *
 * zVecListFPrint() and zVecListPrint() return no value.
 */
__ZM_EXPORT zVecList *zVecListFScan(FILE *fp, zVecList *list);
#define zVecListScan(l) zVecListFScan( stdin, l )
__ZM_EXPORT void zVecListFPrint(FILE *fp, const zVecList *list);
#define zVecListPrint(l) zVecListFPrint( stdout, l )

/*! \struct zVecAddrList
 * \brief list of pointers to vectors.
 *
 * zVecAddrList is a list of pointers to vectors, which does not own the vectors. It is a different
 * type from zVecList, which owns vectors.
 *
 * In C++, the destructor destroys the list by zVecAddrListDestroy(), which does not free vectors.
 * A list can be moved, but not copied. insertHead(v) and insertTail(v) insert a pointer to a vector
 * \a v. A cell taken out by deleteHead(), deleteTail() or purge() has to be freed by the caller. The
 * methods that would make cells shared or lost are not available in the same way with zVecList.
 */
#ifdef __cplusplus
ZEDA_DEF_LIST_CLASS( _zVecAddrList, zVecAddrListCell, zVec );
struct zVecAddrList : public _zVecAddrList {
  zVecAddrList() {}
  zVecAddrList(zVecAddrList &&src) noexcept { zListMoveTo( &src, this ); }
  zVecAddrList(const zVecAddrList &) = delete;
  zVecAddrList &operator=(const zVecAddrList &) = delete;
  ~zVecAddrList();
  zVecAddrListCell *insertHead(zVec v);
  zVecAddrListCell *insertTail(zVec v);
  void destroy();
  /* methods that would make cells shared or lost */
  void init() = delete;
  void insertHead(zVecAddrListCell *) = delete;
  void insertTail(zVecAddrListCell *) = delete;
  void spliceA(_zVecAddrList *) = delete;
  void spliceZ(_zVecAddrList *) = delete;
};
#else
ZEDA_DEF_LIST_CLASS( zVecAddrList, zVecAddrListCell, zVec );
#endif /* __cplusplus */

/*! \brief insert a pointer to a vector to a list of pointers to vectors.
 *
 * zVecAddrListInsertHead() and zVecAddrListInsertTail() insert a pointer to a vector \a v to the
 * head and the tail of a list of pointers to vectors \a list, respectively. \a v itself is not copied.
 * \return
 * zVecAddrListInsertHead() and zVecAddrListInsertTail() return a pointer to the inserted cell, or the
 * null pointer if they fail to allocate memory.
 */
__ZM_EXPORT zVecAddrListCell *zVecAddrListInsertHead(zVecAddrList *list, zVec v);
__ZM_EXPORT zVecAddrListCell *zVecAddrListInsertTail(zVecAddrList *list, zVec v);

/*! \brief destroy a list of pointers to vectors.
 *
 * zVecAddrListDestroy() destroys a list of pointers to vectors \a list. The vectors are not freed.
 */
__ZM_EXPORT void zVecAddrListDestroy(zVecAddrList *list);

__END_DECLS

#ifdef __cplusplus
inline zVecList::~zVecList(){ zVecListDestroy( this ); }
inline zVecListCell *zVecList::insertHead(zVec v){ return zVecListInsertHead( this, v ); }
inline zVecListCell *zVecList::insertTail(zVec v){ return zVecListInsertTail( this, v ); }
inline void zVecList::destroy(){ zVecListDestroy( this ); }
inline double zVecList::nearestNeighbor(const zVec v, zVec *nn) const { return zVecListNN( this, v, nn ); }
inline void zVecList::rdp(double (* metric)(const zVec,const zVec,const zVec,void*), void *util, double tol){ zVecListRDP( this, metric, util, tol ); }
inline zVecList *zVecList::fscan(FILE *fp){ zVecListDestroy( this ); return zVecListFScan( fp, this ); }
inline void zVecList::fprint(FILE *fp) const { zVecListFPrint( fp, this ); }

inline zVecAddrList::~zVecAddrList(){ zVecAddrListDestroy( this ); }
inline zVecAddrListCell *zVecAddrList::insertHead(zVec v){ return zVecAddrListInsertHead( this, v ); }
inline zVecAddrListCell *zVecAddrList::insertTail(zVec v){ return zVecAddrListInsertTail( this, v ); }
inline void zVecAddrList::destroy(){ zVecAddrListDestroy( this ); }
#endif /* __cplusplus */


#endif /* __ZM_VEC_LIST_H__ */
