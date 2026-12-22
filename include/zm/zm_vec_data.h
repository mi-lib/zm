/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_data - abstract class of a set of vectors.
 */

#ifndef __ZM_VEC_DATA_H__
#define __ZM_VEC_DATA_H__

#include <zm/zm_vec.h>

ZDECL_STRUCT( zVecData );

/*! \struct zVecDataMethod
 * \brief methods of a set of vectors.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zVecDataMethod ){
  void (* destroy)(zVecData*);
  int (* size)(zVecData*);
  int (* capacity)(zVecData*);
  bool (* is_empty)(zVecData*);
  bool (* add)(zVecData*, const zVec);
  void (* rewind)(zVecData*);
  zVec (* peek)(zVecData*);
  zVec (* fetch)(zVecData*);
};

/*! \struct zVecData
 * \brief a set of vectors.
 *
 * zVecData abstracts an array and a list of vectors so that functions can deal with a set of vectors
 * regardless of its representation. The vectors are visited by zVecDataRewind() and zVecDataFetch().
 *
 * A set of vectors either owns the vectors or refers to them.
 * zVecDataInitArray(), zVecDataInitList() and zVecDataInitAddrList() create an empty set that owns
 * a container, to which vectors are added by zVecDataAdd().
 *  - zVecDataInitArray() allocates \a capacity \a dim-dimensional vectors in advance. zVecDataAdd()
 *    copies a vector to the next one, and fails if the set is full or the sizes of vectors mismatch.
 *  - zVecDataInitList() creates a list, to which zVecDataAdd() adds a clone of a vector.
 *  - zVecDataInitAddrList() creates a list, to which zVecDataAdd() adds a pointer to a vector,
 *    namely, the vector itself is not copied.
 * zVecDataAssignArray(), zVecDataAssignList() and zVecDataAssignAddrList() make a set that refers to
 * an existing array of vectors, list of vectors and list of pointers to vectors, respectively. Vectors
 * cannot be added to the set.
 *
 * zVecDataDestroy() destroys a set of vectors. It frees the container and the vectors owned by the
 * set, while it does not free those referred to by the set. Namely, a set created by
 * zVecDataInitAddrList() frees the list but not the vectors, and a set made by zVecDataAssignArray(),
 * zVecDataAssignList() or zVecDataAssignAddrList() frees nothing. After destroyed, the set is the same with that initialized
 * by zVecDataInit().
 *
 * In C++, constructors zVecData(), zVecData(array) and zVecData(list) work in the same way with
 * zVecDataInit(), zVecDataAssignArray() and zVecDataAssignList() or zVecDataAssignAddrList()
 * according to the type of \a list, respectively, and the destructor
 * destroys the set. toTree(tree) destroys a tree \a tree, and works in the same way with
 * zVecDataToTree(). addToTree(tree) adds copies of the vectors to \a tree without destroying it in the
 * same way with zVecTreeAddData(). addTree(tree) works in the same way with zVecTreeToData().
 */
ZDEF_DECLED_STRUCT( __ZM_CLASS_EXPORT, zVecData ){
  /*! \cond */
  union{
    zVecArray *array;
    zVecList *list;
    zVecAddrList *addrlist;
    const zVecArray *array_ref;
    const zVecList *list_ref;
    const zVecAddrList *addrlist_ref;
  } data;
  union{
    int i;
    zVecListCell *cp;
    zVecAddrListCell *acp;
  } pointer;
  /*! \endcond */
  const zVecDataMethod *method;
#ifdef __cplusplus
  zVecData();
  zVecData(const zVecArray *array);
  zVecData(const zVecList *list);
  zVecData(const zVecAddrList *list);
  zVecData(const zVecData &) = delete;
  zVecData &operator=(const zVecData &) = delete;
  ~zVecData();
  zVecData *initArray(int dim, int capacity);
  zVecData *initList();
  zVecData *initAddrList();
  zVecData *assignArray(const zVecArray *array);
  zVecData *assignList(const zVecList *list);
  zVecData *assignAddrList(const zVecAddrList *list);
  zVecData *assignData(const zVecData *src);
  void destroy();
  int size();
  int capacity();
  bool isEmpty();
  bool ownsVectors();
  bool clear();
  bool add(const zVec v);
  void rewind();
  zVec peek();
  zVec fetch();
  double nearestNeighbor(const zVec v, zVec *nn);
  zVec selectRand();
  zVecTree *toTree(zVecTree *tree);
  zVecTree *addToTree(zVecTree *tree);
  zVecData *addTree(const zVecTree *tree);
  void fprint(FILE *fp);
  void print();
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief initialize, create and assign a set of vectors.
 *
 * zVecDataInit() initializes a set of vectors \a data as an empty set, to which no vector can be added.
 * zVecDataInitArray() creates \a data as an array of \a capacity \a dim-dimensional vectors.
 * zVecDataInitList() creates \a data as a list of vectors.
 * zVecDataInitAddrList() creates \a data as a list of pointers to vectors.
 * zVecDataAssignArray(), zVecDataAssignList() and zVecDataAssignAddrList() make \a data refer to an
 * array \a array, a list \a list of vectors and a list \a list of pointers to vectors, respectively.
 * zVecDataAssignData() makes \a data refer to the array or the list of another set \a src. It is
 * useful to visit vectors of \a src with a cursor independent of that of \a src. \a data has to be
 * used while \a src is not destroyed.
 * See zVecData for the ownership of vectors.
 * \return
 * These functions return a pointer \a data, if they succeed. If they fail, the null pointer is
 * returned, and \a data is initialized as an empty set.
 */
__ZM_EXPORT zVecData *zVecDataInit(zVecData *data);
__ZM_EXPORT zVecData *zVecDataInitArray(zVecData *data, int dim, int capacity);
__ZM_EXPORT zVecData *zVecDataInitList(zVecData *data);
__ZM_EXPORT zVecData *zVecDataInitAddrList(zVecData *data);
__ZM_EXPORT zVecData *zVecDataAssignArray(zVecData *data, const zVecArray *array);
__ZM_EXPORT zVecData *zVecDataAssignList(zVecData *data, const zVecList *list);
__ZM_EXPORT zVecData *zVecDataAssignAddrList(zVecData *data, const zVecAddrList *list);
__ZM_EXPORT zVecData *zVecDataAssignData(zVecData *data, const zVecData *src);

/*! \brief basic operations on a set of vectors.
 *
 * zVecDataDestroy() destroys a set of vectors \a data. See zVecData for the vectors freed.
 * zVecDataSize() is the number of vectors in \a data.
 * zVecDataCapacity() is the maximum number of vectors that \a data can contain. It is INT_MAX for a
 * list.
 * zVecDataIsEmpty() is the true value if \a data has no vectors.
 * zVecDataAdd() adds a vector \a v to \a data. It returns the true value if it succeeds, or the false
 * value otherwise.
 * zVecDataRewind() moves the cursor of \a data to the first vector.
 * zVecDataPeek() returns the vector at the cursor of \a data.
 * zVecDataFetch() returns the vector at the cursor of \a data, and moves the cursor to the next.
 * zVecDataPeek() and zVecDataFetch() return the null pointer if the cursor is at the end of \a data.
 * Call zVecDataRewind() before visiting vectors, since the cursor is not updated by zVecDataAdd().
 * Vectors added by zVecDataAdd() are visited in the order of addition. Vectors in an assigned list
 * are visited in the same order with zListForEach().
 */
#define zVecDataDestroy(data)  (data)->method->destroy( data )
#define zVecDataSize(data)     (data)->method->size( data )
#define zVecDataCapacity(data) (data)->method->capacity( data )
#define zVecDataIsEmpty(data)  (data)->method->is_empty( data )
#define zVecDataAdd(data,v)    (data)->method->add( data, v )
#define zVecDataRewind(data)   (data)->method->rewind( data )
#define zVecDataPeek(data)     (data)->method->peek( data )
#define zVecDataFetch(data)    (data)->method->fetch( data )

/*! \brief check if a set of vectors owns vectors, and clear it.
 *
 * zVecDataOwnsVectors() checks if a set of vectors \a data owns vectors, namely, if it is created by
 * zVecDataInitArray() or zVecDataInitList(). zVecDataAdd() adds a copy of a vector to such a set.
 *
 * zVecDataClear() removes all vectors from \a data created by zVecDataInitArray(), zVecDataInitList()
 * or zVecDataInitAddrList(). Vectors in an array are kept for reuse, and those in a list are freed. A
 * list of addresses frees its cells, but not the vectors referred to. It does not clear a set made by
 * zVecDataAssignArray(), zVecDataAssignList(), zVecDataAssignAddrList() or zVecDataAssignData(),
 * since the container is not
 * owned by the set.
 * \return
 * zVecDataOwnsVectors() returns the true value if \a data owns vectors, or the false value otherwise.
 * zVecDataClear() returns the true value if it succeeds. If \a data refers to a container, it returns
 * the false value.
 */
__ZM_EXPORT bool zVecDataOwnsVectors(const zVecData *data);
__ZM_EXPORT bool zVecDataClear(zVecData *data);

/*! \brief nearest neighbor in a set of vectors.
 *
 * zVecDataNN() finds the nearest neighbor to a vector \a v in a set of vectors \a data. A pointer to
 * the nearest neighbor is stored in \a nn. If \a data is empty, the null pointer is stored in \a nn.
 * \return
 * zVecDataNN() returns the distance between \a v and the nearest neighbor, or HUGE_VAL if \a data is
 * empty.
 */
__ZM_EXPORT double zVecDataNN(zVecData *data, const zVec v, zVec *nn);

/*! \brief select a vector of a set of vectors randomly.
 *
 * zVecDataSelectRand() selects a vector of a set of vectors \a data randomly with the uniform
 * probability. The cursor of \a data is not moved. It takes a constant time if \a data is an array,
 * and a time proportional to the number of vectors if \a data is a list.
 * \return
 * zVecDataSelectRand() returns a pointer to the selected vector, or the null pointer if \a data is
 * empty.
 */
__ZM_EXPORT zVec zVecDataSelectRand(zVecData *data);

/*! \brief print a set of vectors.
 *
 * zVecDataFPrint() prints values of vectors in a set \a data to a file \a fp, one vector in a line.
 * zVecDataPrint() prints them to the standard output.
 */
__ZM_EXPORT void zVecDataFPrint(FILE *fp, zVecData *data);
#define zVecDataPrint(data) zVecDataFPrint( stdout, data )

/*! \brief conversion between a set of vectors and a tree of vectors.
 *
 * zVecTreeAddData() adds copies of vectors in a set \a data to a tree of vectors \a tree.
 * zVecDataToTree() initializes \a tree for vectors of the size of the first vector in \a data, and
 * adds copies of vectors in \a data to it. \a data has to have at least one vector.
 * zVecTreeToData() adds vectors in \a tree to \a data by zVecDataAdd(). If \a data is a list of
 * addresses created by zVecDataInitAddrList(), it refers to the vectors in \a tree, which are valid
 * until \a tree is destroyed.
 * \return
 * zVecTreeAddData() returns a pointer \a tree, or the null pointer if it fails to add a vector, where
 * the vectors added before the failure remain in \a tree.
 * zVecDataToTree() returns a pointer \a tree, or the null pointer if \a data is empty or it fails to
 * create the tree. If it fails, \a tree is not touched when \a data is empty, and is destroyed
 * otherwise.
 * zVecTreeToData() returns a pointer \a data, or the null pointer if it fails to add a vector.
 * \sa
 * zVecTreeInit, zVecTreeAdd
 */
__ZM_EXPORT zVecTree *zVecTreeAddData(zVecTree *tree, zVecData *data);
__ZM_EXPORT zVecTree *zVecDataToTree(zVecData *data, zVecTree *tree);
__ZM_EXPORT zVecData *zVecTreeToData(const zVecTree *tree, zVecData *data);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVecData::zVecData(){ zVecDataInit( this ); }
inline zVecData::zVecData(const zVecArray *array){ zVecDataAssignArray( this, array ); }
inline zVecData::zVecData(const zVecList *list){ zVecDataAssignList( this, list ); }
inline zVecData::zVecData(const zVecAddrList *list){ zVecDataAssignAddrList( this, list ); }
inline zVecData::~zVecData(){ zVecDataDestroy( this ); }
inline zVecData *zVecData::initArray(int dim, int capacity){ zVecDataDestroy( this ); return zVecDataInitArray( this, dim, capacity ); }
inline zVecData *zVecData::initList(){ zVecDataDestroy( this ); return zVecDataInitList( this ); }
inline zVecData *zVecData::initAddrList(){ zVecDataDestroy( this ); return zVecDataInitAddrList( this ); }
inline zVecData *zVecData::assignArray(const zVecArray *array){ zVecDataDestroy( this ); return zVecDataAssignArray( this, array ); }
inline zVecData *zVecData::assignList(const zVecList *list){ zVecDataDestroy( this ); return zVecDataAssignList( this, list ); }
inline zVecData *zVecData::assignAddrList(const zVecAddrList *list){ zVecDataDestroy( this ); return zVecDataAssignAddrList( this, list ); }
inline zVecData *zVecData::assignData(const zVecData *src){ zVecDataDestroy( this ); return zVecDataAssignData( this, src ); }
inline void zVecData::destroy(){ zVecDataDestroy( this ); }
inline int zVecData::size(){ return zVecDataSize( this ); }
inline int zVecData::capacity(){ return zVecDataCapacity( this ); }
inline bool zVecData::isEmpty(){ return zVecDataIsEmpty( this ); }
inline bool zVecData::ownsVectors(){ return zVecDataOwnsVectors( this ); }
inline bool zVecData::clear(){ return zVecDataClear( this ); }
inline bool zVecData::add(const zVec v){ return zVecDataAdd( this, v ); }
inline void zVecData::rewind(){ zVecDataRewind( this ); }
inline zVec zVecData::peek(){ return zVecDataPeek( this ); }
inline zVec zVecData::fetch(){ return zVecDataFetch( this ); }
inline double zVecData::nearestNeighbor(const zVec v, zVec *nn){ return zVecDataNN( this, v, nn ); }
inline zVec zVecData::selectRand(){ return zVecDataSelectRand( this ); }
inline zVecTree *zVecData::toTree(zVecTree *tree){ zVecTreeDestroy( tree ); return zVecDataToTree( this, tree ); }
inline zVecTree *zVecData::addToTree(zVecTree *tree){ return zVecTreeAddData( tree, this ); }
inline zVecData *zVecData::addTree(const zVecTree *tree){ return zVecTreeToData( tree, this ); }
inline void zVecData::fprint(FILE *fp){ zVecDataFPrint( fp, this ); }
inline void zVecData::print(){ zVecDataPrint( this ); }
#endif /* __cplusplus */

#endif /* __ZM_VEC_DATA_H__ */
