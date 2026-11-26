// Independent checks of the production B-spline/NURBS derivatives and the assembled physical G matrix.
// The scalar reference uses second-order automatic differentiation of Cox-de Boor recursion; G is checked
// against finite differences of the production spatial gradient, perturbing global X and inverting the map
// with an independent Newton iteration. The fixture has a warped 125-control-point map, irregular spans,
// degrees (2,3,2), and nonseparable positive weights in all three directions. No reference output is recorded.
// Run through CTest in a writable isolated directory; the input reader may create the fixture's .out file.
#include "iga/feibspline.h"
#include "iga/feinurbs.h"
#include "iga/iga.h"
#include "sm/Elements/igaelements.h"
#include "sm/Elements/3D/space3delementevaluator.h"
#include "oofemtxtdatareader.h"
#include "engngm.h"
#include "domain.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "util.h"
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <type_traits>

using namespace oofem;

// Independent second-order automatic differentiation of scalar arithmetic.
// The reciprocal uses the truncated geometric series 1/(a+z)=(1-z/a+(z/a)^2)/a.
struct Jet {
    double v;
    std::array<double, 3> d{};
    double h[3][3]{};
    Jet( double value = 0 ) :
        v( value ) {}
    static Jet variable( double value, int dim )
    {
        Jet r( value );
        r.d[dim] = 1;
        return r;
    }
};
Jet operator+( const Jet &a, const Jet &b )
{
    Jet r( a.v + b.v );
    for ( int i = 0; i < 3; i++ ) {
        r.d[i] = a.d[i] + b.d[i];
        for ( int j = 0; j < 3; j++ )
            r.h[i][j] = a.h[i][j] + b.h[i][j];
    }
    return r;
}
Jet operator-( const Jet &a, const Jet &b )
{
    Jet r( a.v - b.v );
    for ( int i = 0; i < 3; i++ ) {
        r.d[i] = a.d[i] - b.d[i];
        for ( int j = 0; j < 3; j++ )
            r.h[i][j] = a.h[i][j] - b.h[i][j];
    }
    return r;
}
Jet operator*( const Jet &a, const Jet &b )
{
    Jet r( a.v * b.v );
    for ( int i = 0; i < 3; i++ ) {
        r.d[i] = a.d[i] * b.v + a.v * b.d[i];
        for ( int j = 0; j < 3; j++ )
            r.h[i][j] = a.h[i][j] * b.v + a.d[i] * b.d[j] + a.d[j] * b.d[i] + a.v * b.h[i][j];
    }
    return r;
}
Jet operator/( const Jet &a, double b ) { return a * Jet( 1 / b ); }
Jet reciprocal( const Jet &a )
{
    Jet z = ( a - Jet( a.v ) ) / a.v;
    return ( Jet( 1 ) - z + z * z ) / a.v;
}
Jet basis( int i, int p, const Jet &u, double branch, const std::vector<double> &knots )
{
    if ( p == 0 ) return Jet( branch >= knots[i] && branch < knots[i + 1] ? 1 : 0 );
    double a = knots[i + p] - knots[i], b = knots[i + p + 1] - knots[i + 1];
    Jet r;
    if ( a > 0 ) r = r + ( u - Jet( knots[i] ) ) / a * basis( i, p - 1, u, branch, knots );
    if ( b > 0 ) r = r + ( Jet( knots[i + p + 1] ) - u ) / b * basis( i + 1, p - 1, u, branch, knots );
    return r;
}
FloatArray auditArray( const std::vector<double> &a )
{
    FloatArray r( (int)a.size() );
    for ( int i = 0; i < (int)a.size(); i++ )
        r[i] = a[i];
    return r;
}
template <class Base>
class AuditPatch : public Base
{
public:
    AuditPatch( const std::vector<int> &p, const std::vector<std::vector<double> > &knots ) :
        Base( (int)p.size() )
    {
        for ( int i = 0; i < (int)p.size(); i++ ) {
            this->degree[i]                = p[i];
            this->knotVector[i]            = auditArray( knots[i] );
            this->numberOfControlPoints[i] = (int)knots[i].size() - p[i] - 1;
        }
    }
    void setWeights( const std::vector<double> &a ) { this->weights = auditArray( a ); }
    // The parametric basis is protected in the interpolation (the elements use evaldNdx and evald2Ndx2).
    using Base::evalBasis;
};
class Geometry : public FEIIGAElementGeometryWrapper
{
    FloatArray zero{ 0., 0., 0. };

public:
    Geometry( const IntArray *span = nullptr ) :
        FEIIGAElementGeometryWrapper( nullptr, span ) {}
    int giveNumberOfVertices() const override { return 0; }
    const FloatArray &giveVertexCoordinates( int ) const override { return zero; }
};
struct Stats {
    long checks     = 0;
    double maxBasis = 0, maxPartition = 0, maxGFiniteDifference = 0, maxGCoordinate = 0, maxGSymmetry = 0;
    int basisCases = 0, gPoints = 0;
};
void compare( double a, double b, double &maximum, long &checks )
{
    if ( !std::isfinite( a ) || !std::isfinite( b ) ) throw std::runtime_error( "Nonfinite comparison" );
    maximum = std::max( maximum, std::abs( a - b ) / std::max( { 1., std::abs( a ), std::abs( b ) } ) );
    checks++;
}
int spanAt( double x, int p, const std::vector<double> &knots )
{
    int n = (int)knots.size() - p - 1;
    if ( x == knots.back() ) return n - 1;
    for ( int i = p; i < n; i++ )
        if ( x >= knots[i] && x < knots[i + 1] ) return i;
    throw std::runtime_error( "Invalid span" );
}
template <class Base>
void basisCase( int nsd, bool rational, Stats &stats )
{
    std::vector<int> p = { 2, 3, 2 };
    p.resize( nsd );
    std::vector<std::vector<double> > knots = { { 0, 0, 0, .23, .67, 1, 1, 1 }, { 0, 0, 0, 0, .42, 1, 1, 1, 1 }, { 0, 0, 0, .48, .81, 1, 1, 1 } };
    knots.resize( nsd );
    std::array<int, 3> n = { 5, 5, 1 };
    if ( nsd == 3 ) n[2] = 5;
    int count = n[0] * n[1] * n[2];
    std::vector<double> w( count, 1 );
    if ( rational )
        for ( int k = 0; k < n[2]; k++ )
            for ( int j = 0; j < n[1]; j++ )
                for ( int i = 0; i < n[0]; i++ )
                    w[i + n[0] * ( j + n[1] * k )] = .8 + .15 * std::sin( .7 * i + 1.1 * j + .4 * k ) + .03 * i + .04 * j + .02 * k + .03 * ( ( i + 2 * j + 3 * k ) % 5 );
    AuditPatch<Base> patch( p, knots );
    if constexpr ( std::is_same_v<Base, NURBSInterpolation> ) patch.setWeights( w );
    const int pa[6] = { 0, 1, 2, 1, 0, 0 }, pb[6] = { 0, 1, 2, 2, 2, 1 };
    for ( int test = 0; test < 16; test++ ) {
        std::vector<double> x( nsd );
        for ( int d = 0; d < nsd; d++ )
            x[d] = test == 12 ? 0 : test == 13 ? 1
                : test == 14                   ? knots[d][p[d] + 1]
                : test == 15                   ? knots[d][knots[d].size() - p[d] - 2]
                                               : std::fmod( .113 + .167 * test + .149 * d, .94 ) + .02;
        IntArray span( nsd );
        for ( int d = 0; d < nsd; d++ )
            span[d] = spanAt( x[d], p[d], knots[d] );
        std::vector<Jet> a( count );
        Jet denominator;
        for ( int k = 0; k < n[2]; k++ )
            for ( int j = 0; j < n[1]; j++ )
                for ( int i = 0; i < n[0]; i++ ) {
                    int indices[3] = { i, j, k };
                    Jet value( w[i + n[0] * ( j + n[1] * k )] );
                    for ( int d = 0; d < nsd; d++ )
                        value = value * basis( indices[d], p[d], Jet::variable( x[d], d ), x[d] == 1 ? 1 - 1e-12 : x[d], knots[d] );
                    a[i + n[0] * ( j + n[1] * k )] = value;
                    denominator                    = denominator + value;
                }
        Jet inv = reciprocal( denominator );
        for ( auto &v : a )
            v = v * inv;
        for ( bool explicitSpan : { false, true } ) {
            Geometry geometry( explicitSpan ? &span : nullptr );
            FloatMatrix result;
            IntArray cps;
            patch.evalBasis( 2, auditArray( x ), geometry, result, cps );
            int expectedRows = ( p[0] + 1 ) * ( p[1] + 1 ) * ( nsd == 3 ? p[2] + 1 : 1 ), cols = nsd == 3 ? 10 : 6;
            if ( result.giveNumberOfRows() != expectedRows || result.giveNumberOfColumns() != cols ) throw std::runtime_error( "Derivative dimensions" );
            IntArray mask;
            patch.giveKnotSpanBasisFuncMask( span, mask );
            std::vector<double> sums( cols, 0 );
            int row = 0;
            for ( int k = nsd == 3 ? span[2] - p[2] : 0; k <= ( nsd == 3 ? span[2] : 0 ); k++ )
                for ( int j = span[1] - p[1]; j <= span[1]; j++ )
                    for ( int i = span[0] - p[0]; i <= span[0]; i++ ) {
                        int global = i + n[0] * ( j + n[1] * k );
                        if ( mask[row] != global + 1 || cps[row] != global + 1 ) throw std::runtime_error( "Basis mask ordering" );
                        const Jet &ref = a[global];
                        for ( int c = 0; c < cols; c++ ) {
                            double expected;
                            if ( c == 0 )
                                expected = ref.v;
                            else if ( c <= nsd )
                                expected = ref.d[c - 1];
                            else if ( nsd == 2 ) {
                                int u[] = { 0, 1, 0 }, v[] = { 0, 1, 1 };
                                expected = ref.h[u[c - 3]][v[c - 3]];
                            } else
                                expected = ref.h[pa[c - 4]][pb[c - 4]];
                            compare( result( row, c ), expected, stats.maxBasis, stats.checks );
                            sums[c] += result( row, c );
                        }
                        row++;
                    }
            for ( int c = 0; c < cols; c++ )
                compare( sums[c], c == 0 ? 1. : 0., stats.maxPartition, stats.checks );
            stats.basisCases++;
        }
    }
}
struct Access : Space3dStructuralElementEvaluator {
    static auto G() { return &Access::computeGMatrixAt; }
};
using Matrix3 = std::array<std::array<double, 3>, 3>;
Matrix3 inverse( const Matrix3 &a )
{
    Matrix3 r{};
    double det = a[0][0] * ( a[1][1] * a[2][2] - a[1][2] * a[2][1] ) - a[0][1] * ( a[1][0] * a[2][2] - a[1][2] * a[2][0] ) + a[0][2] * ( a[1][0] * a[2][1] - a[1][1] * a[2][0] );
    if ( std::abs( det ) < 1e-14 ) throw std::runtime_error( "Singular Newton map" );
    for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ )
            r[i][j] = ( a[( j + 1 ) % 3][( i + 1 ) % 3] * a[( j + 2 ) % 3][( i + 2 ) % 3] - a[( j + 1 ) % 3][( i + 2 ) % 3] * a[( j + 2 ) % 3][( i + 1 ) % 3] ) / det;
    return r;
}
FloatArray invertMap( FEInterpolation &interp, const FEICellGeometry &geometry, const FloatArray &start, const FloatArray &target )
{
    FloatArray xi = start;
    for ( int iteration = 0; iteration < 10; iteration++ ) {
        FloatArray position;
        interp.local2global( position, xi, geometry );
        double error = 0;
        for ( int i = 0; i < 3; i++ )
            error = std::max( error, std::abs( position[i] - target[i] ) );
        if ( error < 2e-14 ) return xi;
        Matrix3 jac{};
        double h = 1e-6;
        for ( int b = 0; b < 3; b++ ) {
            FloatArray plus = xi, minus = xi;
            plus[b] += h;
            minus[b] -= h;
            FloatArray xp, xm;
            interp.local2global( xp, plus, geometry );
            interp.local2global( xm, minus, geometry );
            for ( int m = 0; m < 3; m++ )
                jac[m][b] = ( xp[m] - xm[m] ) / ( 2 * h );
        }
        Matrix3 inv = inverse( jac );
        for ( int b = 0; b < 3; b++ )
            for ( int m = 0; m < 3; m++ )
                xi[b] -= inv[b][m] * ( position[m] - target[m] );
    }
    throw std::runtime_error( "Inverse map did not converge" );
}
void geometryCase( const char *path, Stats &stats )
{
    OOFEMTXTDataReader reader( path );
    auto model = InstanciateProblem( reader, _processor, 0, nullptr, false );
    reader.finish();
    model->checkProblemConsistency();
    model->init();
    auto element = dynamic_cast<NURBSSpace3dElement *>( model->giveDomain( 1 )->giveElement( 1 ) );
    if ( !element ) throw std::runtime_error( "Wrong element type" );
    auto interp  = element->giveInterpolation();
    auto bspline = dynamic_cast<BSplineInterpolation *>( interp );
    auto method  = Access::G();
    int v[3][3]  = { { 0, 5, 4 }, { 8, 1, 3 }, { 7, 6, 2 } };
    for ( int rule = 0; rule < element->giveNumberOfIntegrationRules(); rule++ ) {
        if ( rule % 3 != 0 && rule != element->giveNumberOfIntegrationRules() - 1 ) continue;
        auto ir     = element->giveIntegrationRule( rule );
        int gpIndex = 0;
        for ( GaussPoint *gp : *ir ) {
            if ( gpIndex++ != 0 ) continue;
            FloatMatrix G;
            ( static_cast<Space3dStructuralElementEvaluator &>( *element ).*method )( gp, G );
            FEIIGAElementGeometryWrapper geometry( element, ir->giveKnotSpan() );
            IntArray mask;
            bspline->giveKnotSpanBasisFuncMask( *ir->giveKnotSpan(), mask );
            const auto &xi = gp->giveNaturalCoordinates();
            FloatArray x;
            interp->local2global( x, xi, geometry );
            int rows = mask.giveSize();
            if ( G.giveNumberOfRows() != 27 || G.giveNumberOfColumns() != 3 * rows ) throw std::runtime_error( "G dimensions" );
            for ( int j = 0; j < 3; j++ )
                for ( int k = 0; k < 3; k++ ) {
                    double sum           = 0;
                    double coordinate[3] = { 0, 0, 0 };
                    for ( int a = 0; a < rows; a++ ) {
                        double h = G( 9 * k + v[0][j], 3 * a );
                        sum += h;
                        auto X = geometry.giveVertexCoordinates( mask[a] );
                        for ( int m = 0; m < 3; m++ )
                            coordinate[m] += X[m] * h;
                        compare( h, G( 9 * j + v[0][k], 3 * a ), stats.maxGSymmetry, stats.checks );
                        for ( int i = 1; i < 3; i++ )
                            compare( h, G( 9 * k + v[i][j], 3 * a + i ), stats.maxGSymmetry, stats.checks );
                        for ( int i = 0; i < 3; i++ )
                            for ( int other = 0; other < 3; other++ )
                                if ( i != other ) compare( G( 9 * k + v[i][j], 3 * a + other ), 0., stats.maxGSymmetry, stats.checks );
                    }
                    compare( sum, 0, stats.maxGCoordinate, stats.checks );
                    for ( double value : coordinate )
                        compare( value, 0, stats.maxGCoordinate, stats.checks );
                }
            for ( double h : { 2e-5, 5e-6 } )
                for ( int k = 0; k < 3; k++ ) {
                    FloatArray xp = x, xm = x;
                    xp[k] += h;
                    xm[k] -= h;
                    auto plus = invertMap( *interp, geometry, xi, xp ), minus = invertMap( *interp, geometry, xi, xm );
                    FloatMatrix dp, dm;
                    interp->evaldNdx( dp, plus, geometry );
                    interp->evaldNdx( dm, minus, geometry );
                    for ( int a = 0; a < rows; a++ )
                        for ( int j = 0; j < 3; j++ )
                            compare( G( 9 * k + v[0][j], 3 * a ), ( dp( a, j ) - dm( a, j ) ) / ( 2 * h ), stats.maxGFiniteDifference, stats.checks );
                }
            stats.gPoints++;
        }
    }
}
int main( int argc, char **argv )
{
    try {
        Stats s;
        basisCase<BSplineInterpolation>( 2, false, s );
        basisCase<NURBSInterpolation>( 2, true, s );
        basisCase<BSplineInterpolation>( 3, false, s );
        basisCase<NURBSInterpolation>( 3, true, s );
        if ( argc != 2 ) throw std::runtime_error( "usage: iga_gradient_probe <absolute fixture path>" );
        geometryCase( argv[1], s );
        std::cout << std::setprecision( 16 ) << "PROBE_RESULT {\"checks\":" << s.checks << ",\"basis_cases\":" << s.basisCases << ",\"geometry_points\":" << s.gPoints << ",\"basis_error\":" << s.maxBasis << ",\"partition_error\":" << s.maxPartition << ",\"G_FD_error\":" << s.maxGFiniteDifference << ",\"G_coordinate_error\":" << s.maxGCoordinate << ",\"G_symmetry_error\":" << s.maxGSymmetry << "}\n";
        return s.maxBasis < 1e-10 && s.maxPartition < 1e-10 && s.gPoints >= 4 && s.basisCases == 128 && s.maxGFiniteDifference < 3e-7 && s.maxGCoordinate < 1e-10 && s.maxGSymmetry < 1e-10 ? 0 : 2;
    } catch ( const std::exception &e ) {
        std::cerr << "PROBE_ERROR " << e.what() << "\n";
        return 1;
    }
}
