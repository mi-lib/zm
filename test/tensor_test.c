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
static bool idx_next(int rank, const int shape[], int idx[])
{
  int i;

  for( i=rank-1; i>=0; i-- ){
    if( ++idx[i] < shape[i] ) return true;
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
  } while( idx_next( t->rank, t->shape, idx ) );
}

void assert_alloc(void)
{
  zTensor t;
  int shape[] = { 2, 3, 4 }, capacity[] = { 3, 5, 6 };
  int idx[] = { 1, 2, 3 }, bad[] = { 2, 0, 0 };

  t = zTensorAllocCapacity( 3, shape, capacity );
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
  } while( idx_next( t->rank, t->shape, idx ) );
  return true;
}

void assert_insert_delete(void)
{
  zTensor t;
  int shape[] = { 3, 4, 5 }, capacity[] = { 6, 7, 8 };
  int axis;
  bool result_ins = true, result_del = true, result_cap = true;

  for( axis=0; axis<3; axis++ ){
    t = zTensorAllocCapacity( 3, shape, capacity );
    fill_idx( t );
    if( !zTensorInsert( t, axis, 1, 2, -1 ) || t->shape[axis] != shape[axis] + 2 ||
        !check_insdel( t, axis, 1, 2, true, -1 ) ) result_ins = false;
    if( zTensorInsert( t, axis, 0, 2, 0 ) || t->shape[axis] != shape[axis] + 2 ) result_cap = false;
    zTensorFree( t );
    t = zTensorAllocCapacity( 3, shape, capacity );
    fill_idx( t );
    if( !zTensorDelete( t, axis, 1, 2 ) || t->shape[axis] != shape[axis] - 2 ||
        !check_insdel( t, axis, 1, 2, false, 0 ) ) result_del = false;
    if( zTensorDelete( t, axis, 1, shape[axis] ) ) result_del = false;
    zTensorFree( t );
  }
  zAssert( zTensorInsert, result_ins );
  zAssert( zTensorInsert (capacity), result_cap );
  zAssert( zTensorDelete, result_del );
}

void assert_reserve_shrink(void)
{
  zTensor t, org;
  int shape[] = { 3, 4, 5 };
  int axis;
  bool result = true;

  org = zTensorAlloc( 3, shape );
  fill_idx( org );
  for( axis=0; axis<3; axis++ ){
    t = zTensorClone( org );
    if( !zTensorReserve( t, axis, 9 ) || t->capacity[axis] != 9 || !zTensorMatch( t, org ) ) result = false;
    if( !zTensorInsert( t, axis, 3, 4, 0 ) || !zTensorDelete( t, axis, 3, 4 ) || !zTensorMatch( t, org ) ) result = false;
    if( !zTensorShrink( t ) || t->capacity[axis] != shape[axis] || !zTensorMatch( t, org ) ) result = false;
    zTensorFree( t );
  }
  zAssert( zTensorReserve + zTensorShrink, result );
  zTensorFree( org );
}

void assert_view(void)
{
  zTensor t;
  zTensorStruct v, w;
  int shape[] = { 3, 4, 5 }, capacity[] = { 4, 6, 7 };
  int vs[3], vst[3], ws[3], wst[3];
  int idx[3], vidx[2];
  bool result_sel = true, result_slc = true;
  zMatStruct m;
  zVecStruct vec;

  t = zTensorAllocCapacity( 3, shape, capacity );
  fill_idx( t );
  zTensorSelect( t, 1, 2, &v, vs, vst );
  memset( idx, 0, sizeof(idx) );
  do{
    vidx[0] = idx[0]; vidx[1] = idx[2];
    if( idx[1] == 2 && *zTensorElemPtrNC( &v, vidx ) != val_at( 3, idx ) ) result_sel = false;
  } while( idx_next( 3, shape, idx ) );
  zAssert( zTensorSelect, result_sel && v.rank == 2 && v.shape[0] == 3 && v.shape[1] == 5 );
  zTensorSlice( t, 2, 1, 3, &w, ws, wst );
  {
    int sidx[3], oidx[3];

    memset( sidx, 0, sizeof(sidx) );
    do{
      oidx[0] = sidx[0]; oidx[1] = sidx[1]; oidx[2] = sidx[2] + 1;
      if( *zTensorElemPtrNC( &w, sidx ) != val_at( 3, oidx ) ) result_slc = false;
    } while( idx_next( 3, ws, sidx ) );
  }
  zAssert( zTensorSlice, result_slc && w.shape[2] == 3 && zTensorElemNum(&w) == 36 );
  /* matrix view of a selected tensor with a gap in each row */
  zTensorSelect( t, 0, 1, &v, vs, vst );
  zTensorToMat( &v, &m );
  zAssert( zTensorToMat, zMatRowSizeNC(&m) == 4 && zMatColSizeNC(&m) == 5 && zMatElemNC(&m,2,3) == 20304 );
  zTensorSelect( &v, 0, 2, &w, ws, wst );
  zTensorToVec( &w, &vec );
  zAssert( zTensorToVec, zVecSizeNC(&vec) == 5 && zVecElemNC(&vec,3) == 20304 );
  zTensorFree( t );
}

void assert_arith(void)
{
  zTensor t1, t2, t3, t4;
  zTensorStruct v1, v2;
  int s1[3], st1[3], s2[3], st2[3];
  int shape[] = { 2, 3, 4 }, capacity[] = { 3, 3, 7 };

  t1 = zTensorAllocCapacity( 3, shape, capacity );
  t2 = zTensorAlloc( 3, shape );
  t3 = zTensorAlloc( 3, shape );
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
  zTensorMulElem( t1, t1, t3 );
  zTensorSetAll( t2, 1 );
  zAssert( zTensorMulElem + zTensorDot, zIsTol( zTensorDot( t3, t2 ) - zTensorSqrSum( t1 ), TOL ) );
  /* views with different strides */
  zTensorSlice( t1, 2, 1, 2, &v1, s1, st1 );
  t4 = zTensorClone( &v1 );
  zTensorSlice( t3, 2, 2, 2, &v2, s2, st2 );
  zTensorCopy( &v1, &v2 );
  zAssert( zTensorCopy (view), zTensorMatch( &v2, t4 ) && zTensorCopy( t1, t4 ) == NULL );
  zTensorFree( t1 );
  zTensorFree( t2 );
  zTensorFree( t3 );
  zTensorFree( t4 );
}

void assert_io(void)
{
  zTensor t, t2, t3;
  int shape[] = { 2, 3, 4 }, capacity[] = { 3, 5, 6 };
  FILE *fp;
  ZTK ztk;
  zBinFile bf;
  bool result;

  t = zTensorAllocCapacity( 3, shape, capacity );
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
      t3 = zTensorAllocCapacity( 3, shape, capacity );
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
  int shape[] = { 2, 3 }, capacity[] = { 4, 3 }, vs[2], vst[2];
  int i;
  bool result = true;

  zTensorRingAlloc( &ring, 4, 2, shape, capacity );
  t = zTensorAlloc( 2, shape );
  for( i=0; i<6; i++ ){
    zTensorSetAll( t, i );
    zTensorRingPush( &ring, t );
  }
  for( i=0; i<4; i++ ){
    zTensorRingGet( &ring, i, &v, vs, vst );
    if( zTensorElem2NC(&v,1,2) != 5 - i ) result = false;
  }
  zAssert( zTensorRingPush + zTensorRingGet, result && zTensorRingGet( &ring, 4, &v, vs, vst ) == NULL );
  result = zTensorRingInsert( &ring, 0, 1, 2, -1 );
  zTensorRingGet( &ring, 1, &v, vs, vst );
  zAssert( zTensorRingInsert, result && v.shape[0] == 4 && zTensorElem2NC(&v,0,0) == 4 &&
    zTensorElem2NC(&v,1,2) == -1 && zTensorElem2NC(&v,3,1) == 4 && !zTensorRingInsert( &ring, 0, 0, 1, 0 ) );
  zTensorRingDelete( &ring, 0, 1, 2 );
  result = zTensorRingResize( &ring, 2 );
  for( i=0; i<2; i++ ){
    zTensorRingGet( &ring, i, &v, vs, vst );
    if( zTensorElem2NC(&v,1,2) != 5 - i ) result = false;
  }
  zTensorRingResize( &ring, 5 );
  zTensorRingGet( &ring, 1, &v, vs, vst );
  if( zTensorElem2NC(&v,0,0) != 4 ) result = false;
  zTensorRingGet( &ring, 2, &v, vs, vst );
  if( zTensorElem2NC(&v,0,0) != 0 ) result = false;
  zAssert( zTensorRingResize, result && zTensorRingLen(&ring) == 5 );
  zTensorFree( t );
  zTensorRingFree( &ring );
}

int main(void)
{
  zRandInit();
  assert_alloc();
  assert_insert_delete();
  assert_reserve_shrink();
  assert_view();
  assert_arith();
  assert_io();
  assert_ring();
  return EXIT_SUCCESS;
}
