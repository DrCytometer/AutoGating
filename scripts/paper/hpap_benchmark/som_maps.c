/* som_maps.c
 *
 * Training of a self-organising map and mapping of events to its nodes, with
 * the arithmetic of the FlowSOM package (Euclidean distance) in the same order,
 * so codes and nodes are the same to the last bit.  The distances to all nodes
 * are added up marker by marker, which the compiler can do for several nodes
 * at once, and the events are not copied.
 *
 * Used by som_maps.R.
 */

#include <math.h>
#include <float.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>

#if defined(__GNUC__) && !defined(__clang__)
#define FAST __attribute__((optimize("O3", "no-math-errno", "no-trapping-math"), noinline))
#else
#define FAST
#endif

/* Euclidean distance of event v (p values) to every node. */
FAST static void distances( const double *restrict v, const double *restrict codes, int p, int m, double *restrict d )
{
    for ( int c = 0; c < m; c++ ) d[ c ] = 0.0;
    for ( int j = 0; j < p; j++ ) {
        const double x = v[ j ];
        const double *restrict w = codes + (size_t) j * m;
        for ( int c = 0; c < m; c++ ) {
            const double t = x - w[ c ];
            d[ c ] += t * t;
        }
    }
    for ( int c = 0; c < m; c++ ) d[ c ] = sqrt( d[ c ] );
}

/* data: events x markers; start: nodes x markers; grid: nodes x nodes. */
SEXP train_map( SEXP data, SEXP start, SEXP grid, SEXP alphas, SEXP radii, SEXP rlen )
{
    const int n = nrows( data ), p = ncols( data ), m = nrows( start );
    const double *x = REAL( data ), *between = REAL( grid );
    const double a0 = REAL( alphas )[ 0 ], a1 = REAL( alphas )[ 1 ];
    const double r0 = REAL( radii )[ 0 ], r1 = REAL( radii )[ 1 ];
    const int steps = asInteger( rlen ) * n;
    SEXP out = PROTECT( duplicate( start ) );
    double *codes = REAL( out );
    double *d = (double *) R_alloc( m, sizeof( double ) ), *v = (double *) R_alloc( p, sizeof( double ) );
    double threshold = r0, change = 1.0;
    const double step = ( r0 - r1 ) / (double) steps;

    GetRNGstate();
    for ( int k = 0; k < steps; k++ ) {
        if ( k % 1024 == 0 ) R_CheckUserInterrupt();
        if ( k % n == 0 ) {
            if ( change < 1 ) k = steps;
            change = 0.0;
        }
        const int i = (int) ( n * unif_rand() );
        for ( int j = 0; j < p; j++ ) v[ j ] = x[ i + (size_t) j * n ];
        distances( v, codes, p, m, d );
        int best = 0;
        for ( int c = 0; c < m; c++ ) if ( d[ c ] < d[ best ] ) best = c;

        if ( threshold < 1.0 ) threshold = 0.5;
        const double alpha = a0 - ( a0 - a1 ) * (double) k / (double) steps;
        for ( int c = 0; c < m; c++ ) {
            if ( between[ c + (size_t) m * best ] > threshold ) continue;
            for ( int j = 0; j < p; j++ ) {
                const double t = v[ j ] - codes[ c + (size_t) j * m ];
                change += fabs( t );
                codes[ c + (size_t) j * m ] += t * alpha;
            }
        }
        threshold -= step;
    }
    PutRNGstate();
    UNPROTECT( 1 );
    return out;
}

/* Nearest node of every event. */
SEXP map_events( SEXP data, SEXP nodes )
{
    const int n = nrows( data ), p = ncols( data ), m = nrows( nodes );
    const double *x = REAL( data ), *codes = REAL( nodes );
    double *d = (double *) R_alloc( m, sizeof( double ) ), *v = (double *) R_alloc( p, sizeof( double ) );
    SEXP out = PROTECT( allocVector( INTSXP, n ) );
    int *node = INTEGER( out );
    for ( int i = 0; i < n; i++ ) {
        if ( i % 1024 == 0 ) R_CheckUserInterrupt();
        for ( int j = 0; j < p; j++ ) v[ j ] = x[ i + (size_t) j * n ];
        distances( v, codes, p, m, d );
        int best = -1;
        double least = DBL_MAX;
        for ( int c = 0; c < m; c++ ) if ( d[ c ] < least ) { least = d[ c ]; best = c; }
        node[ i ] = best + 1;
    }
    UNPROTECT( 1 );
    return out;
}
