#include <zm/zm_nurbs.h>

static void seq_make(zSeq &seq, int n)
{
  for(int i=0; i<n; i++ )
    seq.enqueue( zVecCreateList( 2, (double)i, (double)(i*i) ), 0.1*(i+1) );
}

void assert_seq()
{
  zSeq seq, seq2;
  zSeqCell *cp;
  FILE *fp;
  bool result;

  zAssert( C++::zSeq (constructor), zListIsEmpty( &seq ) );
  seq_make( seq, 5 );
  cp = seq.jump( 2 );
  result = zListSize( &seq ) == 5 && zVecElemNC(cp->data.v,0) == 2 && cp->data.dt == 0.1*3;
  zAssert( C++::zSeq (enqueue + jump), result );
  fp = tmpfile();
  seq.fprint( fp );
  rewind( fp );
  seq2.fscan( fp );
  rewind( fp );
  seq2.fscan( fp ); /* the previous vectors are freed */
  fclose( fp );
  result = zListSize( &seq2 ) == 5;
  for( cp=zListTail(&seq2); result && cp!=zListRoot(&seq2); cp=zListCellNext(cp) ) ;
  result = result && zVecEqual( seq.jump( 4 )->data.v, seq2.jump( 4 )->data.v, zTOL ) && zIsTiny( seq.jump( 4 )->data.dt - seq2.jump( 4 )->data.dt );
  zAssert( C++::zSeq (fprint + fscan), result );
  cp = seq.dequeue();
  result = zVecElemNC(cp->data.v,0) == 0 && zListSize( &seq ) == 4;
  zSeqCellFree( cp );
  seq._free();
  seq._free();
  zAssert( C++::zSeq (dequeue + free), result && zListIsEmpty( &seq ) );
}

void assert_nurbs()
{
  zSeq seq;
  zNURBS nurbs, nurbs2, empty;
  zVec v1, v2;
  bool result, result_order = false, result_order0 = false;
  int i;

  seq_make( seq, 5 );
  try{ zNURBS n( &seq, 5 ); } catch( std::invalid_argument & ){ result_order = true; }
  try{ zNURBS n( &seq, 0 ); } catch( std::invalid_argument & ){ result_order0 = true; }
  zAssert( C++::zNURBS (invalid order), result_order && result_order0 );
  zNURBS n( &seq, 3 );
  v1 = zVecAlloc( 2 );
  v2 = zVecAlloc( 2 );
  result = n.cpNum() == 5 && n.knotNum() == 9 && n.slice() == ZM_BSPLINE_DEFAULT_SLICE &&
    zVecEqual( n.vec( n.knotS(), v1 ), n.cp( 0 ), zTOL ) && zVecEqual( n.vec( n.knotE(), v1 ), n.cp( 4 ), zTOL );
  zAssert( C++::zNURBS (constructor + vec), result );
  nurbs2.create( &seq, 2 ); /* destroyed by clone() */
  n.clone( &nurbs2 );
  for( result=true, i=0; i<=10; i++ )
    if( !zVecEqual( n.vec( n.knotSlice( i ), v1 ), nurbs2.vec( nurbs2.knotSlice( i ), v2 ), zTOL ) ) result = false;
  zAssert( C++::zNURBS (clone), result );
  n.knotScale( 0, 2 );
  n.setWeight( 2, 2.0 );
  n.setSlice( 10 );
  result = n.knotS() == 0 && n.knotE() == 2 && n.weight( 2 ) == 2.0 && n.slice() == 10 && n.knotSlice( 5 ) == 1;
  zAssert( C++::zNURBS (knot + weight + slice), result );
  result = nurbs.create( &seq, 3 ) && nurbs.cpNum() == 5;
  nurbs.destroy();
  nurbs.destroy();
  zAssert( C++::zNURBS (create + destroy), result && nurbs.cpNum() == 0 && empty.cpNum() == 0 );
  zVecFree( v1 );
  zVecFree( v2 );
}

int main()
{
  assert_seq();
  assert_nurbs();
  return 0;
}
