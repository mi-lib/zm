#include <zm/zm_tensor.h>

#define TOL (1.0e-12)

/* a value determined from an index. */
static double val_at(int rank, const int idx[])
{
  int i;
  double v = 0;

  for( i=0; i<rank; i++ ) v = v * 100 + idx[i] + 1;
  return v;
}

/* move an index to the next one in row-major order. */
static bool idx_next(int rank, const int size[], int idx[])
{
  int i;

  for( i=rank-1; i>=0; i-- ){
    if( ++idx[i] < size[i] ) return true;
    idx[i] = 0;
  }
  return false;
}

/* fill a tensor with values determined from indices. */
static void fill_idx(zTensor t)
{
  int idx[8];

  if( zTensorElemNum( t ) == 0 ) return;
  memset( idx, 0, sizeof(idx) );
  do{
    *zTensorElemPtrNC( t, idx ) = val_at( t->rank, idx );
  } while( idx_next( t->rank, t->size, idx ) );
}

void assert_alloc(void)
{
  zTensor t;
  int size[] = { 2, 3, 4 }, capacity[] = { 3, 5, 6 };
  int idx[] = { 1, 2, 3 }, bad[] = { 2, 0, 0 };

  t = zTensorAllocCapacity( 3, size, capacity );
  zAssert( zTensorAllocCapacity,
    t && zTensorElemNum(t) == 24 && zTensorStride(t,2) == 1 && zTensorStride(t,1) == 6 && zTensorStride(t,0) == 30 &&
    zTensorRowNum(t) == 6 && zTensorAbsMax(t) == 0 );
  fill_idx( t );
  zAssert( zTensorElemPtr, *zTensorElemPtr( t, idx ) == val_at( 3, idx ) && zTensorElemPtr( t, bad ) == NULL &&
    zTensorElem3NC(t,1,2,3) == val_at( 3, idx ) );
  zTensorFree( t );
  t = zTensorAllocList( 0 );
  zAssert( zTensorAllocList (rank 0), t && zTensorElemNum(t) == 1 && zTensorRowNum(t) == 1 );
  zTensorFree( t );
  t = zTensorAllocList( 2, 0, 3 );
  zAssert( zTensorAllocList (empty), t && zTensorElemNum(t) == 0 && zTensorRowNum(t) == 0 );
  zTensorFree( t );
}

/* check if a tensor has the values of the original filled tensor after inserting and deleting. */
static bool check_insdel(zTensor t, int axis, int pos, int n, bool ins, double val)
{
  int idx[8], org[8], i;

  if( zTensorElemNum( t ) == 0 ) return true;
  memset( idx, 0, sizeof(idx) );
  do{
    for( i=0; i<t->rank; i++ ) org[i] = idx[i];
    if( ins ){
      if( idx[axis] >= pos && idx[axis] < pos + n ){
        if( *zTensorElemPtrNC( t, idx ) != val ) return false;
        continue;
      }
      if( idx[axis] >= pos + n ) org[axis] -= n;
    } else{
      if( idx[axis] >= pos ) org[axis] += n;
    }
    if( *zTensorElemPtrNC( t, idx ) != val_at( t->rank, org ) ) return false;
  } while( idx_next( t->rank, t->size, idx ) );
  return true;
}

void assert_insert_delete(void)
{
  zTensor t;
  int size[] = { 3, 4, 5 }, capacity[] = { 6, 7, 8 };
  int axis;
  bool result_ins = true, result_del = true, result_cap = true;

  for( axis=0; axis<3; axis++ ){
    t = zTensorAllocCapacity( 3, size, capacity );
    fill_idx( t );
    if( !zTensorInsert( t, axis, 1, 2, -1 ) || t->size[axis] != size[axis] + 2 ||
        !check_insdel( t, axis, 1, 2, true, -1 ) ) result_ins = false;
    if( zTensorInsert( t, axis, 0, 2, 0 ) || t->size[axis] != size[axis] + 2 ) result_cap = false;
    zTensorFree( t );
    t = zTensorAllocCapacity( 3, size, capacity );
    fill_idx( t );
    if( !zTensorDelete( t, axis, 1, 2 ) || t->size[axis] != size[axis] - 2 ||
        !check_insdel( t, axis, 1, 2, false, 0 ) ) result_del = false;
    if( zTensorDelete( t, axis, 1, size[axis] ) ) result_del = false;
    zTensorFree( t );
  }
  zAssert( zTensorInsert, result_ins );
  zAssert( zTensorInsert (capacity), result_cap );
  zAssert( zTensorDelete, result_del );
}

void assert_reserve_shrink(void)
{
  zTensor t, org;
  int size[] = { 3, 4, 5 };
  int axis;
  bool result = true;

  org = zTensorAlloc( 3, size );
  fill_idx( org );
  for( axis=0; axis<3; axis++ ){
    t = zTensorClone( org );
    if( !zTensorReserve( t, axis, 9 ) || t->capacity[axis] != 9 || !zTensorMatch( t, org ) ) result = false;
    if( !zTensorInsert( t, axis, 3, 4, 0 ) || !zTensorDelete( t, axis, 3, 4 ) || !zTensorMatch( t, org ) ) result = false;
    if( !zTensorShrink( t ) || t->capacity[axis] != size[axis] || !zTensorMatch( t, org ) ) result = false;
    zTensorFree( t );
  }
  zAssert( zTensorReserve + zTensorShrink, result );
  zTensorFree( org );
}

void assert_view(void)
{
  zTensor t;
  zTensorStruct v, w;
  int size[] = { 3, 4, 5 }, capacity[] = { 4, 6, 7 };
  int idx[3], vidx[2];
  bool result_sel = true, result_slc = true;
  zMatStruct m;
  zVecStruct vec;

  t = zTensorAllocCapacity( 3, size, capacity );
  fill_idx( t );
  zTensorInit( &v );
  zTensorInit( &w );
  zTensorSelect( t, 1, 2, &v );
  memset( idx, 0, sizeof(idx) );
  do{
    vidx[0] = idx[0]; vidx[1] = idx[2];
    if( idx[1] == 2 && *zTensorElemPtrNC( &v, vidx ) != val_at( 3, idx ) ) result_sel = false;
  } while( idx_next( 3, size, idx ) );
  zAssert( zTensorSelect, result_sel && v.rank == 2 && v.size[0] == 3 && v.size[1] == 5 );
  zTensorSlice( t, 2, 1, 3, &w );
  {
    int sidx[3], oidx[3];

    memset( sidx, 0, sizeof(sidx) );
    do{
      oidx[0] = sidx[0]; oidx[1] = sidx[1]; oidx[2] = sidx[2] + 1;
      if( *zTensorElemPtrNC( &w, sidx ) != val_at( 3, oidx ) ) result_slc = false;
    } while( idx_next( 3, w.size, sidx ) );
  }
  zAssert( zTensorSlice, result_slc && w.size[2] == 3 && zTensorElemNum(&w) == 36 );
  /* matrix view of a selected tensor with a gap in each row */
  zTensorSelect( t, 0, 1, &v );
  zTensorToMat( &v, &m );
  zAssert( zTensorToMat, zMatRowSizeNC(&m) == 4 && zMatColSizeNC(&m) == 5 && zMatElemNC(&m,2,3) == 20304 );
  zTensorSelect( &v, 0, 2, &w );
  zTensorToVec( &w, &vec );
  zAssert( zTensorToVec, zVecSizeNC(&vec) == 5 && zVecElemNC(&vec,3) == 20304 );
  zAssert( zTensorSelect (invalid range), !zTensorSelect( t, 0, 3, &w ) && w.mode == ZEDA_ARRAY_NONE && !w.size );
  zTensorDestroy( &v );
  zTensorDestroy( &w );
  zTensorFree( t );
}

void assert_arith(void)
{
  zTensor t1, t2, t3, t4;
  zTensorStruct v1, v2;
  int size[] = { 2, 3, 4 }, capacity[] = { 3, 3, 7 };

  t1 = zTensorAllocCapacity( 3, size, capacity );
  t2 = zTensorAlloc( 3, size );
  t3 = zTensorAlloc( 3, size );
  zTensorRandUniform( t1, -1, 1 );
  zTensorRandUniform( t2, -1, 1 );
  zTensorAdd( t1, t2, t3 );
  zTensorSubDRC( t3, t2 );
  zAssert( zTensorAdd + zTensorSubDRC, zTensorEqual( t1, t3, TOL ) );
  zTensorCat( t1, 2.5, t2, t3 );
  zTensorCatDRC( t3, -2.5, t2 );
  zAssert( zTensorCat + zTensorCatDRC, zTensorEqual( t1, t3, TOL ) );
  zTensorMul( t1, 3, t3 );
  zTensorMulDRC( t3, 1.0/3 );
  zAssert( zTensorMul + zTensorMulDRC, zTensorEqual( t1, t3, TOL ) );
  zTensorDiv( t1, 4, t3 );
  zTensorMulDRC( t3, 4 );
  zAssert( zTensorDiv, zTensorEqual( t1, t3, TOL ) && zTensorDiv( t1, 0, t3 ) == NULL );
  zTensorMul( t1, 1.0e-310, t3 ); /* the reciprocal of the divisor is not a normal number */
  zTensorDivDRC( t3, 1.0e-310 );
  zAssert( zTensorDivDRC, zTensorEqual( t1, t3, TOL ) && zTensorDivDRC( t3, 0 ) == NULL );
  zTensorMulElem( t1, t1, t3 );
  zTensorSetAll( t2, 1 );
  zAssert( zTensorMulElem + zTensorDot, zIsTol( zTensorDot( t3, t2 ) - zTensorSqrSum( t1 ), TOL ) );
  /* views with different strides */
  zTensorInit( &v1 );
  zTensorInit( &v2 );
  zTensorSlice( t1, 2, 1, 2, &v1 );
  t4 = zTensorClone( &v1 );
  zTensorSlice( t3, 2, 2, 2, &v2 );
  zTensorCopy( &v1, &v2 );
  zAssert( zTensorCopy (view), zTensorMatch( &v2, t4 ) && zTensorCopy( t1, t4 ) == NULL );
  zTensorDestroy( &v1 );
  zTensorDestroy( &v2 );
  zTensorFree( t1 );
  zTensorFree( t2 );
  zTensorFree( t3 );
  zTensorFree( t4 );
}

/* layouts of tensors of sizes (3, 4, 2, 5) with various strides. */
#define LAYOUT_NUM 7

typedef struct{
  zTensor holder;      /* allocated tensor */
  zTensorStruct view;  /* tensor to be tested */
} layout_t;

static void layout_make(layout_t *l, int k)
{
  int size[] = { 3, 4, 2, 5 };
  int cap0[] = { 6, 4, 2, 5 };    /* contiguous */
  int cap1[] = { 3, 6, 2, 5 };    /* the last two axes are contiguous */
  int cap3[] = { 3, 4, 2, 7 };    /* only the last axis is contiguous */
  int size5[] = { 3, 4, 2, 5, 3 };
  int size_s[] = { 3, 4, 4, 5 };

  zTensorInit( &l->view );
  switch( k ){
  case 0: l->holder = zTensorAlloc( 4, size ); break;
  case 1: l->holder = zTensorAllocCapacity( 4, size, cap0 ); break;
  case 2: l->holder = zTensorAllocCapacity( 4, size, cap1 ); break;
  case 3: l->holder = zTensorAllocCapacity( 4, size, cap3 ); break;
  case 4: /* uniform but non-unit stride */
    l->holder = zTensorAlloc( 5, size5 );
    zTensorSelect( l->holder, 4, 1, &l->view );
    return;
  case 5: /* a slice along the third axis */
    l->holder = zTensorAlloc( 4, size_s );
    zTensorSlice( l->holder, 2, 1, 2, &l->view );
    return;
  case 6: /* every other element along the fourth axis, laid with a uniform stride as a whole */
    size5[3] = 10;
    l->holder = zTensorAlloc( 5, size5 );
    zTensorSelect( l->holder, 4, 2, &l->view );
    l->view.size[3] = l->view.capacity[3] = 5;
    l->view.stride[3] *= 2;
    return;
  default: return;
  }
  zTensorAssign( &l->view, 4, l->holder->size, l->holder->stride, l->holder->buf );
}

/* check elements of a tensor by a reference function of the index. */
static bool check_elem(const zTensorStruct *t, double (* f)(const int *, void *), void *arg)
{
  int idx[8];

  memset( idx, 0, sizeof(idx) );
  do{
    if( *zTensorElemPtrNC( t, idx ) != f( idx, arg ) ) return false;
  } while( idx_next( t->rank, t->size, idx ) );
  return true;
}

static double ref_val(const int *idx, void *arg){ return val_at( 4, idx ); }
static double ref_const(const int *idx, void *arg){ return *(double *)arg; }
static double ref_cat(const int *idx, void *arg){ return val_at( 4, idx ) + *(double *)arg * val_at( 4, idx ) * 2; }
static double ref_sqr(const int *idx, void *arg){ return val_at( 4, idx ) * val_at( 4, idx ); }

/* reference of the inner product in the row-major order. */
static double ref_dot(const zTensorStruct *t1, const zTensorStruct *t2)
{
  int idx[8];
  double d = 0;

  memset( idx, 0, sizeof(idx) );
  do{
    d += *zTensorElemPtrNC( t1, idx ) * *zTensorElemPtrNC( t2, idx );
  } while( idx_next( t1->rank, t1->size, idx ) );
  return d;
}

void assert_layout(void)
{
  layout_t la[LAYOUT_NUM], lb[LAYOUT_NUM], lc[LAYOUT_NUM];
  zTensor t;
  zBinFile bf;
  int a, b, c, i, n, m, idx[] = { 2, 1, 1, 3 };
  double val = 0.5, k = -1.5;
  bool result_set = true, result_copy = true, result_binop = true, result_mul = true, result_dot = true;
  bool result_absmax = true, result_equal = true, result_rand = true, result_zbd = true;

  for( a=0; a<LAYOUT_NUM; a++ ){
    layout_make( &la[a], a ); zTensorSetAll( la[a].holder, -999 ); /* -999 for elements outside the views */
    layout_make( &lb[a], a ); zTensorSetAll( lb[a].holder, -999 );
    layout_make( &lc[a], a ); zTensorSetAll( lc[a].holder, -999 );
  }
  for( a=0; a<LAYOUT_NUM; a++ ){
    zTensorSetAll( &la[a].view, val );
    if( !check_elem( &la[a].view, ref_const, &val ) ) result_set = false;
    fill_idx( &la[a].view );
    *zTensorElemPtrNC( &la[a].view, idx ) = -2e7;
    if( zTensorAbsMax( &la[a].view ) != 2e7 ) result_absmax = false;
    zRandInitSeed( 1 );
    zTensorRandUniform( &la[a].view, -1, 1 );
    zRandInitSeed( 1 );
    zTensorRandUniform( &lb[0].view, -1, 1 );
    if( !zTensorMatch( &la[a].view, &lb[0].view ) ) result_rand = false;
  }
  for( a=0; a<LAYOUT_NUM; a++ )
    for( b=0; b<LAYOUT_NUM; b++ ){
      fill_idx( &la[a].view );
      zTensorZero( &lb[b].view );
      zTensorCopy( &la[a].view, &lb[b].view );
      if( !check_elem( &lb[b].view, ref_val, NULL ) ) result_copy = false;
      if( !zTensorMatch( &la[a].view, &lb[b].view ) ) result_equal = false;
      *zTensorElemPtrNC( &lb[b].view, idx ) += 0.5;
      if( zTensorMatch( &la[a].view, &lb[b].view ) || !zTensorEqual( &la[a].view, &lb[b].view, 0.5 ) ||
          zTensorEqual( &la[a].view, &lb[b].view, 0.25 ) ) result_equal = false;
      zTensorMul( &la[a].view, 2, &lb[b].view );
      zTensorMulElem( &la[a].view, &la[a].view, &lb[b].view );
      if( !check_elem( &lb[b].view, ref_sqr, NULL ) ) result_mul = false;
      zTensorMulDRC( &lb[b].view, 0 );
      zTensorAddDRC( &lb[b].view, &la[a].view );
      if( !check_elem( &lb[b].view, ref_val, NULL ) ) result_mul = false;
      zRandInitSeed( 2 );
      zTensorRandUniform( &la[a].view, -1, 1 );
      zTensorRandUniform( &lb[b].view, -1, 1 );
      if( zTensorDot( &la[a].view, &lb[b].view ) != ref_dot( &la[a].view, &lb[b].view ) ) result_dot = false;
      fill_idx( &la[a].view );
      zTensorMul( &la[a].view, 2, &lb[b].view );
      for( c=0; c<LAYOUT_NUM; c++ ){
        zTensorZero( &lc[c].view );
        zTensorCat( &la[a].view, k, &lb[b].view, &lc[c].view );
        if( !check_elem( &lc[c].view, ref_cat, &k ) ) result_binop = false;
      }
      /* binary file */
      zBinFileOpen( &bf, "tensor_test_layout.zbd", "w" );
      zBinFileInfoSet( &bf, ZBINFILE_CURRENT_VERSION, Z_ENDIAN_LITTLE, 4, 8 );
      zBinFileHeaderFWrite( &bf );
      zTensorFWriteZBD( &bf, &la[a].view );
      zBinFileClose( &bf );
      zBinFileOpen( &bf, "tensor_test_layout.zbd", "r" );
      zBinFileHeaderFRead( &bf );
      zTensorZero( &lb[b].view );
      if( !zTensorCopyFReadZBD( &bf, &lb[b].view ) || !check_elem( &lb[b].view, ref_val, NULL ) ) result_zbd = false;
      zBinFileClose( &bf );
    }
  remove( "tensor_test_layout.zbd" );
  t = zTensorClone( &la[6].view );
  if( !t || !zTensorMatch( t, &la[6].view ) ) result_copy = false;
  zTensorFree( t );
  /* elements outside the views are not touched. */
  for( a=4; a<LAYOUT_NUM; a++ ){
    n = zTensorElemNum( la[a].holder );
    for( m=0, i=0; i<n; i++ )
      if( la[a].holder->buf[i] == -999 && lb[a].holder->buf[i] == -999 && lc[a].holder->buf[i] == -999 ) m++;
    if( m != n - zTensorElemNum( &la[a].view ) ) result_set = false;
  }
  for( a=0; a<LAYOUT_NUM; a++ ){
    zTensorDestroy( &la[a].view );
    zTensorDestroy( &lb[a].view );
    zTensorDestroy( &lc[a].view );
    zTensorFree( la[a].holder );
    zTensorFree( lb[a].holder );
    zTensorFree( lc[a].holder );
  }
  zAssert( zTensorSetAll (layouts), result_set );
  zAssert( zTensorRandUniform (layouts), result_rand );
  zAssert( zTensorAbsMax (layouts), result_absmax );
  zAssert( zTensorCopy + zTensorClone (layouts), result_copy );
  zAssert( zTensorMatch + zTensorEqual (layouts), result_equal );
  zAssert( zTensorMul + zTensorMulElem + zTensorMulDRC + zTensorAddDRC (layouts), result_mul );
  zAssert( zTensorDot (layouts), result_dot );
  zAssert( zTensorCat (layouts), result_binop );
  zAssert( zTensorFWriteZBD + zTensorCopyFReadZBD (layouts), result_zbd );
}

void assert_io(void)
{
  zTensor t, t2, t3;
  int size[] = { 2, 3, 4 }, capacity[] = { 3, 5, 6 };
  FILE *fp;
  ZTK ztk;
  zBinFile bf;
  bool result;

  t = zTensorAllocCapacity( 3, size, capacity );
  zTensorRandUniform( t, -10, 10 );
  /* text */
  fp = fopen( "tensor_test.ztk", "w" );
  fprintf( fp, "[tensor]\nvalue: " );
  zTensorFPrint( fp, t );
  fclose( fp );
  ZTKInit( &ztk );
  ZTKParse( &ztk, "tensor_test.ztk" );
  ZTKTagRewind( &ztk );
  ZTKKeyRewind( &ztk );
  t2 = zTensorFromZTK( &ztk );
  zAssert( zTensorFromZTK + zTensorFPrint, t2 && zTensorMatch( t, t2 ) );
  zTensorZero( t2 );
  ZTKKeyRewind( &ztk );
  result = zTensorCopyFromZTK( t2, &ztk ) && zTensorMatch( t, t2 );
  zTensorFree( t2 );
  t2 = zTensorAllocList( 3, 2, 3, 5 );
  ZTKKeyRewind( &ztk );
  zAssert( zTensorCopyFromZTK, result && !zTensorCopyFromZTK( t2, &ztk ) );
  zTensorFree( t2 );
  ZTKDestroy( &ztk );
  /* binary in both endians */
  for( result=true; ; ){
    int endian;
    for( endian=0; endian<2; endian++ ){
      zBinFileOpen( &bf, "tensor_test.zbd", "w" );
      zBinFileInfoSet( &bf, ZBINFILE_CURRENT_VERSION, endian == 0 ? Z_ENDIAN_LITTLE : Z_ENDIAN_BIG, 4, 8 );
      zBinFileHeaderFWrite( &bf );
      zTensorFWriteZBD( &bf, t );
      zTensorFWriteZBD( &bf, t );
      zBinFileClose( &bf );
      zBinFileOpen( &bf, "tensor_test.zbd", "r" );
      zBinFileHeaderFRead( &bf );
      t2 = zTensorFReadZBD( &bf );
      t3 = zTensorAllocCapacity( 3, size, capacity );
      if( !t2 || !zTensorMatch( t, t2 ) || !zTensorCopyFReadZBD( &bf, t3 ) || !zTensorMatch( t, t3 ) ) result = false;
      zBinFileClose( &bf );
      zTensorFree( t2 );
      zTensorFree( t3 );
    }
    break;
  }
  zAssert( zTensorFWriteZBD + zTensorFReadZBD + zTensorCopyFReadZBD, result );
  remove( "tensor_test.ztk" );
  remove( "tensor_test.zbd" );
  zTensorFree( t );
}

void assert_ring(void)
{
  zTensorRing ring;
  zTensor t;
  zTensorStruct v;
  int size[] = { 2, 3 }, capacity[] = { 4, 3 };
  int i;
  bool result = true;

  zTensorInit( &v );
  zTensorRingAlloc( &ring, 4, 2, size, capacity );
  t = zTensorAlloc( 2, size );
  for( i=0; i<6; i++ ){
    zTensorSetAll( t, i );
    zTensorRingPush( &ring, t );
  }
  for( i=0; i<4; i++ ){
    zTensorRingGet( &ring, i, &v );
    if( zTensorElem2NC(&v,1,2) != 5 - i ) result = false;
  }
  zAssert( zTensorRingPush + zTensorRingGet, result && zTensorRingGet( &ring, 4, &v ) == NULL );
  result = zTensorRingInsert( &ring, 0, 1, 2, -1 );
  zTensorRingGet( &ring, 1, &v );
  zAssert( zTensorRingInsert, result && v.size[0] == 4 && zTensorElem2NC(&v,0,0) == 4 &&
    zTensorElem2NC(&v,1,2) == -1 && zTensorElem2NC(&v,3,1) == 4 && !zTensorRingInsert( &ring, 0, 0, 1, 0 ) );
  zTensorRingDelete( &ring, 0, 1, 2 );
  result = zTensorRingResize( &ring, 2 );
  for( i=0; i<2; i++ ){
    zTensorRingGet( &ring, i, &v );
    if( zTensorElem2NC(&v,1,2) != 5 - i ) result = false;
  }
  zTensorRingResize( &ring, 5 );
  zTensorRingGet( &ring, 1, &v );
  if( zTensorElem2NC(&v,0,0) != 4 ) result = false;
  zTensorRingGet( &ring, 2, &v );
  if( zTensorElem2NC(&v,0,0) != 0 ) result = false;
  zAssert( zTensorRingResize, result && zTensorRingLen(&ring) == 5 );
  zTensorFree( t );
  zTensorRingFree( &ring );
  /* unallocated ring buffer */
  zTensorRingInit( &ring );
  t = zTensorAlloc( 2, size );
  zTensorSelect( t, 0, 0, &v );
  zTensorRingZero( &ring );
  result = zTensorRingLen( &ring ) == 0 && !zTensorRingPush( &ring, t ) && !zTensorRingGet( &ring, 0, &v ) &&
    v.mode == ZEDA_ARRAY_NONE && !zTensorRingInsert( &ring, 0, 0, 1, 0 ) && !zTensorRingDelete( &ring, 0, 0, 1 ) &&
    !zTensorRingReserve( &ring, 0, 5 ) && !zTensorRingShrink( &ring ) && !zTensorRingResize( &ring, 2 ) && !ring.data;
  zTensorRingFree( &ring );
  zAssert( zTensorRing (unallocated), result );
  zTensorDestroy( &v );
  zTensorFree( t );
}

int main(void)
{
  zRandInit();
  assert_alloc();
  assert_insert_delete();
  assert_reserve_shrink();
  assert_view();
  assert_arith();
  assert_layout();
  assert_io();
  assert_ring();
  return EXIT_SUCCESS;
}
