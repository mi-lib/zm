/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_data - abstract class of a set of vectors.
 */

#include <zm/zm_vec_data.h>

/* empty set */

static void _zVecDataDummyDestroy(zVecData *data){}
static int _zVecDataDummySize(zVecData *data){ return 0; }
static int _zVecDataDummyCapacity(zVecData *data){ return 0; }
static bool _zVecDataDummyIsEmpty(zVecData *data){ return true; }
static bool _zVecDataDummyAdd(zVecData *data, const zVec v){ return false; }
static void _zVecDataDummyRewind(zVecData *data){}
static zVec _zVecDataDummyPeek(zVecData *data){ return NULL; }

static const zVecDataMethod _zm_vec_data_method_dummy = {
  _zVecDataDummyDestroy,
  _zVecDataDummySize,
  _zVecDataDummyCapacity,
  _zVecDataDummyIsEmpty,
  _zVecDataDummyAdd,
  _zVecDataDummyRewind,
  _zVecDataDummyPeek,
  _zVecDataDummyPeek,
};

/* array (common to owned and referred arrays) */

static int _zVecDataArraySize(zVecData *data){ return zArraySize(data->data.array_ref); }
static int _zVecDataArrayCapacity(zVecData *data){ return zArraySize(data->data.array_ref); }
static bool _zVecDataArrayIsEmpty(zVecData *data){ return zArraySize(data->data.array_ref) == 0; }
static void _zVecDataArrayRewind(zVecData *data){ data->pointer.i = 0; }
static zVec _zVecDataArrayPeek(zVecData *data){
  return data->pointer.i < zArraySize(data->data.array_ref) ? *zArrayElemNC(data->data.array_ref,data->pointer.i) : NULL;
}
static zVec _zVecDataArrayFetch(zVecData *data){
  zVec v;

  if( ( v = _zVecDataArrayPeek( data ) ) ) data->pointer.i++;
  return v;
}

/* owned array, where the size of the array is the number of vectors added and the capacity is
 * the number of vectors allocated. */

static void _zVecDataArrayDestroy(zVecData *data){
  zArraySetSize( data->data.array, zArrayCapacity(data->data.array) ); /* to free all vectors */
  zVecArrayFree( data->data.array );
  zFree( data->data.array );
  zVecDataInit( data );
}
static int _zVecDataArrayOwnedCapacity(zVecData *data){ return zArrayCapacity(data->data.array); }
static bool _zVecDataArrayAdd(zVecData *data, const zVec v){
  int size;

  if( ( size = zArraySize(data->data.array) ) >= zArrayCapacity(data->data.array) ) return false;
  if( !zVecCopy( v, *zArrayElemNC(data->data.array,size) ) ) return false;
  zArraySetSize( data->data.array, size+1 );
  return true;
}

static const zVecDataMethod _zm_vec_data_method_array = {
  _zVecDataArrayDestroy,
  _zVecDataArraySize,
  _zVecDataArrayOwnedCapacity,
  _zVecDataArrayIsEmpty,
  _zVecDataArrayAdd,
  _zVecDataArrayRewind,
  _zVecDataArrayPeek,
  _zVecDataArrayFetch,
};

/* referred array */

static void _zVecDataRefDestroy(zVecData *data){ zVecDataInit( data ); }

static const zVecDataMethod _zm_vec_data_method_array_ref = {
  _zVecDataRefDestroy,
  _zVecDataArraySize,
  _zVecDataArrayCapacity,
  _zVecDataArrayIsEmpty,
  _zVecDataDummyAdd,
  _zVecDataArrayRewind,
  _zVecDataArrayPeek,
  _zVecDataArrayFetch,
};

/* list (common to owned lists, owned lists of addresses and referred lists) */

static int _zVecDataListSize(zVecData *data){ return zListSize(data->data.list_ref); }
static int _zVecDataListCapacity(zVecData *data){ return INT_MAX; }
static bool _zVecDataListIsEmpty(zVecData *data){ return zListIsEmpty(data->data.list_ref); }
static void _zVecDataListRewind(zVecData *data){ data->pointer.cp = zListTail(data->data.list_ref); }
static zVec _zVecDataListPeek(zVecData *data){
  return data->pointer.cp == zListRoot(data->data.list_ref) ? NULL : data->pointer.cp->data;
}
static zVec _zVecDataListFetch(zVecData *data){
  zVec v;

  if( ( v = _zVecDataListPeek( data ) ) ) data->pointer.cp = zListCellNext(data->pointer.cp);
  return v;
}

/* owned list, which owns vectors */

static void _zVecDataListDestroy(zVecData *data){
  zVecListDestroy( data->data.list );
  zFree( data->data.list );
  zVecDataInit( data );
}
static bool _zVecDataListAdd(zVecData *data, const zVec v){
  return zVecListInsertHead( data->data.list, v ) ? true : false;
}

static const zVecDataMethod _zm_vec_data_method_list = {
  _zVecDataListDestroy,
  _zVecDataListSize,
  _zVecDataListCapacity,
  _zVecDataListIsEmpty,
  _zVecDataListAdd,
  _zVecDataListRewind,
  _zVecDataListPeek,
  _zVecDataListFetch,
};

/* owned list of addresses, which refers to vectors */

static void _zVecDataAddrListDestroy(zVecData *data){
  zVecAddrListDestroy( data->data.list );
  zFree( data->data.list );
  zVecDataInit( data );
}
static bool _zVecDataAddrListAdd(zVecData *data, const zVec v){
  return zVecAddrListInsertHead( data->data.list, v ) ? true : false;
}

static const zVecDataMethod _zm_vec_data_method_addrlist = {
  _zVecDataAddrListDestroy,
  _zVecDataListSize,
  _zVecDataListCapacity,
  _zVecDataListIsEmpty,
  _zVecDataAddrListAdd,
  _zVecDataListRewind,
  _zVecDataListPeek,
  _zVecDataListFetch,
};

/* referred list */

static const zVecDataMethod _zm_vec_data_method_list_ref = {
  _zVecDataRefDestroy,
  _zVecDataListSize,
  _zVecDataListCapacity,
  _zVecDataListIsEmpty,
  _zVecDataDummyAdd,
  _zVecDataListRewind,
  _zVecDataListPeek,
  _zVecDataListFetch,
};

/* initialize a set of vectors as an empty set. */
zVecData *zVecDataInit(zVecData *data)
{
  data->data.array = NULL;
  data->pointer.i = 0;
  data->method = &_zm_vec_data_method_dummy;
  return data;
}

/* create a set of vectors as an array. */
zVecData *zVecDataInitArray(zVecData *data, int dim, int capacity)
{
  zVecDataInit( data );
  if( !( data->data.array = zAlloc( zVecArray, 1 ) ) ){
    ZALLOCERROR();
    zVecDataInit( data );
    return NULL;
  }
  zArrayInit( data->data.array );
  if( !zVecArrayAlloc( data->data.array, dim, capacity ) ){
    zFree( data->data.array );
    zVecDataInit( data );
    return NULL;
  }
  zArraySetSize( data->data.array, 0 );
  data->method = &_zm_vec_data_method_array;
  zVecDataRewind( data );
  return data;
}

/* create a set of vectors as a list. */
static zVecData *_zVecDataInitList(zVecData *data, const zVecDataMethod *method)
{
  zVecDataInit( data );
  if( !( data->data.list = zAlloc( zVecList, 1 ) ) ){
    ZALLOCERROR();
    zVecDataInit( data );
    return NULL;
  }
  zListInit( data->data.list );
  data->method = method;
  zVecDataRewind( data );
  return data;
}

/* create a set of vectors as a list. */
zVecData *zVecDataInitList(zVecData *data)
{
  return _zVecDataInitList( data, &_zm_vec_data_method_list );
}

/* create a set of vectors as a list of addresses. */
zVecData *zVecDataInitAddrList(zVecData *data)
{
  return _zVecDataInitList( data, &_zm_vec_data_method_addrlist );
}

/* make a set of vectors refer to an array. */
zVecData *zVecDataAssignArray(zVecData *data, const zVecArray *array)
{
  zVecDataInit( data );
  if( !array ){
    ZRUNERROR( ZM_ERR_VEC_DATA_NULL );
    return NULL;
  }
  data->data.array_ref = array;
  data->method = &_zm_vec_data_method_array_ref;
  zVecDataRewind( data );
  return data;
}

/* make a set of vectors refer to a list. */
zVecData *zVecDataAssignList(zVecData *data, const zVecList *list)
{
  zVecDataInit( data );
  if( !list ){
    ZRUNERROR( ZM_ERR_VEC_DATA_NULL );
    return NULL;
  }
  data->data.list_ref = list;
  data->method = &_zm_vec_data_method_list_ref;
  zVecDataRewind( data );
  return data;
}

/* make a set of vectors refer to the container of another set. */
zVecData *zVecDataAssignData(zVecData *data, const zVecData *src)
{
  if( src->method == &_zm_vec_data_method_array ||
      src->method == &_zm_vec_data_method_array_ref )
    return zVecDataAssignArray( data, src->data.array_ref );
  if( src->method == &_zm_vec_data_method_list ||
      src->method == &_zm_vec_data_method_addrlist ||
      src->method == &_zm_vec_data_method_list_ref )
    return zVecDataAssignList( data, src->data.list_ref );
  return zVecDataInit( data ); /* empty set */
}

/* check if a set of vectors owns vectors. */
bool zVecDataOwnsVectors(const zVecData *data)
{
  return data->method == &_zm_vec_data_method_array || data->method == &_zm_vec_data_method_list;
}

/* clear a set of vectors that owns its container. */
bool zVecDataClear(zVecData *data)
{
  if( data->method == &_zm_vec_data_method_array )
    zArraySetSize( data->data.array, 0 );
  else
  if( data->method == &_zm_vec_data_method_list )
    zVecListDestroy( data->data.list );
  else
  if( data->method == &_zm_vec_data_method_addrlist )
    zVecAddrListDestroy( data->data.list );
  else{
    ZRUNERROR( ZM_ERR_VEC_DATA_REFERRED );
    return false;
  }
  zVecDataRewind( data );
  return true;
}

/* nearest neighbor in a set of vectors. */
double zVecDataNN(zVecData *data, const zVec v, zVec *nn)
{
  zVec vp;
  double d2, dmin2 = HUGE_VAL;

  *nn = NULL;
  zVecDataRewind( data );
  while( ( vp = zVecDataFetch( data ) ) )
    if( ( d2 = zVecSqrDist( vp, v ) ) < dmin2 ){
      dmin2 = d2;
      *nn = vp;
    }
  return *nn ? sqrt( dmin2 ) : HUGE_VAL;
}

/* select a vector of a set of vectors randomly. */
zVec zVecDataSelectRand(zVecData *data)
{
  zVecListCell *cp;
  int i;

  if( zVecDataIsEmpty( data ) ){
    ZRUNERROR( ZM_ERR_VEC_DATA_EMPTY );
    return NULL;
  }
  i = zRandI( 0, zVecDataSize(data)-1 );
  if( data->method == &_zm_vec_data_method_array || data->method == &_zm_vec_data_method_array_ref )
    return *zArrayElemNC(data->data.array_ref,i);
  zListItem( data->data.list_ref, i, &cp );
  return cp->data;
}

/* print a set of vectors. */
void zVecDataFPrint(FILE *fp, zVecData *data)
{
  zVec v;

  zVecDataRewind( data );
  while( ( v = zVecDataFetch( data ) ) )
    zVecValueNLFPrint( fp, v );
}

/* add vectors in a set to a tree of vectors. */
zVecTree *zVecTreeAddData(zVecTree *tree, zVecData *data)
{
  zVec v;

  zVecDataRewind( data );
  while( ( v = zVecDataFetch( data ) ) )
    if( !zVecTreeAdd( tree, v ) ) return NULL;
  return tree;
}

/* convert a set of vectors to a tree of vectors. */
zVecTree *zVecDataToTree(zVecData *data, zVecTree *tree)
{
  zVec v;

  zVecDataRewind( data );
  if( !( v = zVecDataPeek( data ) ) ){
    ZRUNERROR( ZM_ERR_VEC_DATA_EMPTY );
    return NULL;
  }
  if( !zVecTreeInit( tree, zVecSizeNC(v) ) ) return NULL;
  if( !zVecTreeAddData( tree, data ) ){
    zVecTreeDestroy( tree );
    return NULL;
  }
  return tree;
}

/* add vectors in a node of a tree and its descendants to a set of vectors. */
static bool _zVecTreeToData(const zVecTree *node, zVecData *data)
{
  int i;

  if( !zVecDataAdd( data, node->v ) ) return false;
  for( i=0; i<2; i++ )
    if( node->s[i] && !_zVecTreeToData( node->s[i], data ) ) return false;
  return true;
}

/* add vectors in a tree to a set of vectors. */
zVecData *zVecTreeToData(const zVecTree *tree, zVecData *data)
{
  if( tree->split == -1 ) return data; /* empty tree */
  return _zVecTreeToData( tree, data ) ? data : NULL;
}
