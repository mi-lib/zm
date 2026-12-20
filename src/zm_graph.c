/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_graph - shortest path search on graphs.
 */

#include <zm/zm_graph.h>

/* workspace of a node assigned to node->_work during a search */
typedef struct{
  zGraphNode *node;
  zGraphNode *from;  /* predecessor on the best path found so far */
  double g;          /* cost from the start */
  double f;          /* g + heuristic estimate to the goal */
  double h;          /* heuristic estimate to the goal */
  int heap;          /* index in the heap (-1 if not in the heap) */
} _zGraphSearchWork;
ZEDA_DEF_LIST_CLASS( _zGraphSearchWorkList, _zGraphSearchWorkCell, _zGraphSearchWork );

/* binary heap of workspaces ordered by f */
typedef struct{
  _zGraphSearchWork **buf;
  int size;
  int capacity;
} _zGraphSearchHeap;

static void _zGraphSearchHeapSet(_zGraphSearchHeap *heap, int i, _zGraphSearchWork *w)
{
  heap->buf[i] = w;
  w->heap = i;
}

static void _zGraphSearchHeapUp(_zGraphSearchHeap *heap, int i)
{
  _zGraphSearchWork *w;
  int p;

  for( w=heap->buf[i]; i>0; i=p ){
    p = ( i - 1 ) / 2;
    if( heap->buf[p]->f <= w->f ) break;
    _zGraphSearchHeapSet( heap, i, heap->buf[p] );
  }
  _zGraphSearchHeapSet( heap, i, w );
}

static void _zGraphSearchHeapDown(_zGraphSearchHeap *heap, int i)
{
  _zGraphSearchWork *w;
  int c;

  for( w=heap->buf[i]; ( c = 2*i + 1 ) < heap->size; i=c ){
    if( c + 1 < heap->size && heap->buf[c+1]->f < heap->buf[c]->f ) c++;
    if( w->f <= heap->buf[c]->f ) break;
    _zGraphSearchHeapSet( heap, i, heap->buf[c] );
  }
  _zGraphSearchHeapSet( heap, i, w );
}

static bool _zGraphSearchHeapPush(_zGraphSearchHeap *heap, _zGraphSearchWork *w)
{
  _zGraphSearchWork **buf;
  int capacity;

  if( heap->size == heap->capacity ){
    capacity = heap->capacity == 0 ? 16 : heap->capacity * 2;
    if( !( buf = zRealloc( heap->buf, _zGraphSearchWork*, capacity ) ) ){
      ZALLOCERROR();
      return false;
    }
    heap->buf = buf;
    heap->capacity = capacity;
  }
  heap->buf[heap->size++] = w;
  _zGraphSearchHeapUp( heap, heap->size - 1 );
  return true;
}

static _zGraphSearchWork *_zGraphSearchHeapPop(_zGraphSearchHeap *heap)
{
  _zGraphSearchWork *w;

  w = heap->buf[0];
  w->heap = -1;
  if( --heap->size > 0 ){
    _zGraphSearchHeapSet( heap, 0, heap->buf[heap->size] );
    _zGraphSearchHeapDown( heap, 0 );
  }
  return w;
}

/* assign a workspace to a node if not yet. */
static _zGraphSearchWork *_zGraphSearchWorkGet(_zGraphSearchWorkList *list, zGraphNode *node, zGraphNode *goal, double (* h)(zGraphNode*,zGraphNode*,void*), void *util)
{
  _zGraphSearchWorkCell *cell;

  if( node->_work ) return (_zGraphSearchWork *)node->_work;
  if( !( cell = zAlloc( _zGraphSearchWorkCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  cell->data.node = node;
  cell->data.from = NULL;
  cell->data.g = cell->data.f = HUGE_VAL;
  cell->data.h = h ? h( node, goal, util ) : 0;
  cell->data.heap = -1;
  zListInsertHead( list, cell );
  return (_zGraphSearchWork *)( node->_work = &cell->data );
}

/* pick up the path from the start to the goal. */
static bool _zGraphSearchPath(zGraphNode *start, zGraphNode *goal, zGraphNodePtrList *path)
{
  zGraphNodePtrListCell *cell;
  zGraphNode *node;

  for( node=goal; node; node=((_zGraphSearchWork *)node->_work)->from ){
    if( !( cell = zAlloc( zGraphNodePtrListCell, 1 ) ) ){
      ZALLOCERROR();
      zListDestroy( zGraphNodePtrListCell, path );
      return false;
    }
    cell->data = node;
    zListInsertTail( path, cell );
    if( node == start ) break;
  }
  return true;
}

/* relax the cost of a node adjacent to the node being expanded. */
static bool _zGraphSearchRelax(_zGraphSearchHeap *heap, _zGraphSearchWorkList *worklist, _zGraphSearchWork *w, zGraphNode *node, zGraphEdge *edge, zGraphNode *goal, double (* cost)(zGraphEdge*,void*), double (* h)(zGraphNode*,zGraphNode*,void*), void *util)
{
  _zGraphSearchWork *wn;
  double g;

  if( ( g = w->g + ( cost ? cost( edge, util ) : 1 ) ) >= ( node->_work ? ((_zGraphSearchWork *)node->_work)->g : HUGE_VAL ) )
    return true;
  if( !( wn = _zGraphSearchWorkGet( worklist, node, goal, h, util ) ) ) return false;
  wn->g = g;
  wn->f = g + wn->h;
  wn->from = w->node;
  if( wn->heap >= 0 ){
    _zGraphSearchHeapUp( heap, wn->heap );
    return true;
  }
  return _zGraphSearchHeapPush( heap, wn ); /* new or reopened */
}

/* find the shortest path from the start to the goal by A* algorithm. */
double _zGraphSearchAStar(zGraph *graph, zGraphNode *start, zGraphNode *goal, double (* cost)(zGraphEdge*,void*), double (* h)(zGraphNode*,zGraphNode*,void*), void *util, zGraphNodePtrList *path)
{
  _zGraphSearchWorkList worklist;
  _zGraphSearchWorkCell *wc;
  _zGraphSearchHeap heap = { NULL, 0, 0 };
  _zGraphSearchWork *w;
  zGraphHalf *half;
  double result = HUGE_VAL;

  zListInit( path );
  zListInit( &worklist );
  if( !( w = _zGraphSearchWorkGet( &worklist, start, goal, h, util ) ) ) goto TERMINATE;
  w->g = 0;
  w->f = w->h;
  if( !_zGraphSearchHeapPush( &heap, w ) ) goto TERMINATE;
  while( heap.size > 0 ){
    w = _zGraphSearchHeapPop( &heap );
    if( w->node == goal ){
      if( _zGraphSearchPath( start, goal, path ) ) result = w->g;
      break;
    }
    zGraphNodeForEachOut( w->node, half )
      if( !_zGraphSearchRelax( &heap, &worklist, w, zGraphOutNeighbor(half,zGraphNode), zGraphOutEdge(half,zGraphEdge), goal, cost, h, util ) ) goto TERMINATE;
    if( graph->directed ) continue;
    zGraphNodeForEachIn( w->node, half )
      if( !_zGraphSearchRelax( &heap, &worklist, w, zGraphInNeighbor(half,zGraphNode), zGraphInEdge(half,zGraphEdge), goal, cost, h, util ) ) goto TERMINATE;
  }

 TERMINATE:
  zListForEach( &worklist, wc ) wc->data.node->_work = NULL;
  zListDestroy( _zGraphSearchWorkCell, &worklist );
  zFree( heap.buf );
  return result;
}
