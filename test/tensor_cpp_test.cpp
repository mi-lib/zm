#include <zm/zm_tensor.h>

void assert_tensor_ctor()
{
  int size[] = { 2, 3, 4 }, stride[] = { 12, 4, 1 }, bad[] = { 2, -1, 4 };
  double buf[24];
  bool result_rank = false, result_size = false;

  zTensorStruct t1;
  zAssert( C++::zTensorStruct (default), t1.mode == ZEDA_ARRAY_NONE && zTensorElemNum(&t1) == 0 );
  zTensorStruct t2{ 3, size };
  zAssert( C++::zTensorStruct (alloc), zTensorIsAllocated(&t2) && zTensorSizeIs(&t2,3,size) && zTensorAbsMax(&t2) == 0 );
  zTensorStruct t3{ 3, size, stride, buf };
  zAssert( C++::zTensorStruct (borrow), zTensorIsBorrowed(&t3) && zTensorBufNC(&t3) == buf && zTensorStride(&t3,0) == 12 );
  try{ zTensorStruct t{ -1, size }; }
  catch( std::invalid_argument & ){ result_rank = true; }
  try{ zTensorStruct t{ 3, bad }; }
  catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zTensorStruct (invalid), result_rank && result_size );
}

void assert_tensor_new_delete()
{
  int size[] = { 2, 3 };
  double buf[] = { 1, 2, 3, 4, 5, 6 };
  alignas(zTensorStruct) char place[sizeof(zTensorStruct)];
  zTensor t1, t2, t3, t4, t5;

  t1 = new zTensorStruct{ 2, size };
  t2 = zTensorAlloc( 2, size );
  t3 = new zTensorStruct{ 2, size, NULL, buf };
  t4 = new (place) zTensorStruct{ 2, size };
  t5 = zTensorClone( t3 );
  zAssert( C++::zTensor (new), t1 && zTensorElemNum(t1) == 6 && t2 && t3 && zTensorBufNC(t3) == buf &&
    zTensorElem2NC(t3,1,2) == 6 && (char *)t4 == place && zTensorElemNum(t4) == 6 && zTensorMatch( t3, t5 ) );
  zTensorFree( t1 ); /* created by new, freed by zTensorFree() */
  delete t2;         /* created by zTensorAlloc(), freed by delete */
  delete t3;         /* the borrowed buffer is not freed */
  t4->~zTensorStruct();
  delete t5;         /* a clone allocated by zTensorClone() can be deleted */
  zAssert( C++::zTensor (delete), buf[0] == 1 && buf[5] == 6 );
}

int main()
{
  assert_tensor_ctor();
  assert_tensor_new_delete();
  return 0;
}
