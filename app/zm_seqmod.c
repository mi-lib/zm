/* seqmod - sequence file modifier */

#include <zm/zm.h>

zSeq seq;
char *seqfile;

enum{
  SEQMOD_HELP = 0,
  SEQMOD_COUNT,
  SEQMOD_IP,
  SEQMOD_REV,
  SEQMOD_APPEND,
};
zOption option[] = {
  { "h", "help",        NULL, "display this messages", NULL, false },
  { "c", "count",       NULL, "count steps",           NULL, false },
  { "i", "interpolate", "<dt>", "interpolate sequence every dt second", NULL, false },
  { "r", "reverse",     NULL, "reverse sequence", NULL, false },
  { "a", "append",      NULL, "append sequences", NULL, false },
  { NULL, NULL, NULL, NULL, NULL, false },
};

int seqmodUsage(void)
{
  ZECHO( "usage: seqmod <option> filename [filename]" );
  ZECHO( "<option>" );
  zOptionHelp( option );
  exit( 0 );
}

bool seqmodLoadSequence(char *name)
{
  char buf[BUFSIZ];

  if( !zSeqScanFile( &seq, name ) )
    return false;
  if( !zGetBasename( name, buf, BUFSIZ ) ) return false; /* the directory and the suffix are removed */
  return ( seqfile = zStrClone( buf ) ) ? true : false;
}

void seqmodCount(void)
{
  printf( "0-%d steps\n", zListSize(&seq)-1 );
}

bool seqmodInterpolate(double dt)
{
  int i, dim;
  double t, t0, tn, tp;
  zIP ip;
  zSeq ipseq;
  zVec v;
  char filename[BUFSIZ];
  bool ret = false;

  if( !( dt > 0 ) ){
    ZRUNERROR( "invalid interval %g for interpolation", dt );
    return false;
  }
  if( zListSize(&seq) < 2 ){
    ZRUNERROR( "at least two steps are required for interpolation" );
    return false;
  }
  dim = zVecSize(zListTail(&seq)->data.v);
  if( !( v = zVecAlloc( dim ) ) ){ /* null velocities at the both ends */
    ZALLOCERROR();
    return false;
  }
  memset( &ip, 0, sizeof(zIP) );
  zSeqInit( &ipseq );
  if( !zIPCreateSpline( &ip, &seq, ZSPLINE_FIX_EDGE, v, ZSPLINE_FIX_EDGE, v ) ) goto TERMINATE;
  zVecFree( v );
  /* the time of the first knot is the interval of the first step */
  t0 = zIPTime(&ip,0);
  tn = zIPTime(&ip,zIPSize(&ip)-1);
  for( tp=0, i=0; ; tp=t, i++ ){
    /* the last point is moved to the end if the remaining time is less than the half interval */
    if( tn - ( t = t0 + dt*i ) < 0.5*dt && i > 0 ) t = tn;
    if( !( v = zVecAlloc( dim ) ) || !zSeqEnqueue( &ipseq, v, t - tp ) ){
      ZALLOCERROR();
      goto TERMINATE;
    }
    zIPVec( &ip, t, v );
    if( t == tn ) break;
  }
  v = NULL;
  /* output */
  if( zAppendSuffix( seqfile, "i", filename, BUFSIZ ) )
    ret = zSeqPrintFile( &ipseq, filename ); /* the suffix of the sequence file is added in zSeqPrintFile() */
 TERMINATE:
  zVecFree( v );
  zSeqFree( &ipseq );
  zIPDestroy( &ip );
  return ret;
}

void seqmodReverse(void)
{
  zSeq revseq;
  zSeqCell *cp;
  char filename[BUFSIZ];

  zSeqInit( &revseq );
  while( !zListIsEmpty( &seq ) ){
    cp = zSeqDequeue( &seq );
    zStackPush( &revseq, cp );
  }
  if( zAppendSuffix( seqfile, "r", filename, BUFSIZ ) )
    zSeqPrintFile( &revseq, filename ); /* the suffix of the sequence file is added in zSeqPrintFile() */
  zSeqFree( &revseq );
}

bool seqmodAppend(zStrList *arglist)
{
  zStrListCell *cell;
  zSeq subseq;
  char filename[BUFSIZ];

  if( zListSize(arglist) < 2 ) seqmodUsage();
  cell = zListTail(arglist);
  if( !seqmodLoadSequence( cell->data ) )
    return false;
  cell = zListCellNext(cell);
  zListToHead( arglist, cell ){
    if( !zSeqScanFile( &subseq, cell->data ) ) continue;
    zListSpliceAndMoveZ( &seq, &subseq );
  }
  if( !zAppendSuffix( seqfile, "a", filename, BUFSIZ ) ) return false;
  return zSeqPrintFile( &seq, filename ); /* the suffix of the sequence file is added in zSeqPrintFile() */
}

bool seqmodOperate(int argc, char *argv[])
{
  zStrAddrList arglist;
  bool ret = true;

  if( !zOptionRead( option, argv, &arglist ) ) return false;
  if( option[SEQMOD_HELP].flag )
    seqmodUsage();
  if( option[SEQMOD_APPEND].flag ){
    ret = seqmodAppend( &arglist );
  } else
  if( zListIsEmpty(&arglist) ||
      !seqmodLoadSequence( zListTail(&arglist)->data ) ){
    ret = false;
  }
  zStrAddrListDestroy( &arglist );
  if( !ret ) return false;

  if( option[SEQMOD_COUNT].flag )
    seqmodCount();
  if( option[SEQMOD_IP].flag ) /* interpolate sequence */
    ret = seqmodInterpolate( atof(option[SEQMOD_IP].arg) );
  if( option[SEQMOD_REV].flag ) /* reverse sequence */
    seqmodReverse();
  if( seqfile ) free( seqfile );
  return ret;
}

int main(int argc, char *argv[])
{
  if( argc < 2 ) seqmodUsage();
  if( !seqmodOperate( argc, argv+1 ) ) return 1;
  zSeqFree( &seq );
  return 0;
}
