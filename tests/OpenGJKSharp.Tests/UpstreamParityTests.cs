using OpenGJKSharp.Models;

namespace OpenGJKSharp.Tests;

// Ports of the upstream openGJK unit tests in scalar/tests (subalg_1simplex_test.c,
// subalg_2simplex_test.c, subalg_3simplex_test.c, HFFtest_test.c) and of the
// scalar/examples/c userP.dat / userQ.dat example, at upstream commit 2181131.
// Inputs and expected literals are copied verbatim from the C sources, cases in upstream order.
public class UpstreamParityTests
{
    private const double DblEpsilon = 2.2204460492503131e-16;

    // FLT_EPSILON: cmocka's assert_float_equal also accepts a difference up to
    // max(|a|, |b|) * FLT_EPSILON, which is what lets the rounded literals pass upstream.
    private const double FltEpsilon = 1.1920928955078125e-7;

    // FLOAT_TOL in subalg_1simplex_test.c and subalg_2simplex_test.c: gkEpsilon (DBL_EPSILON).
    private const double Tol12 = DblEpsilon;

    // FLOAT_TOL in subalg_3simplex_test.c: gkEpsilon * 1e1f.
    private const double Tol3 = DblEpsilon * 10;

    // Each upstream function shares one simplex `s` and one `v` ({1, 1, 1} at start) across its
    // cases, so each function maps to one test method that keeps the same state and order.
    // State carried between upstream functions never matters: every case writes all vertices
    // that SubAlgorithm reads, sets nvrtx itself, and every call writes v.

    // Upstream: subalg_1simplex_tets_v1
    [Fact]
    public void Should_MatchUpstream_When_Subalg1SimplexTetsV1()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 2;
        Run(s, v, [1.0, 0.0, 0.0,  0.1, 0.0, 0.0]);
        AssertSimplex(s, v, 1, 0.1, 0.0, 0.0, Tol12);

        s.NVrtx = 2;
        Run(s, v, [-1.0, -3.0, 0.0,  -1.0, -1.0, 0.0]);
        AssertSimplex(s, v, 1, -1.0, -1.0, 0.0, Tol12);
    }

    // Upstream: subalg_1simplex_tets_v12
    [Fact]
    public void Should_MatchUpstream_When_Subalg1SimplexTetsV12()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 2;
        Run(s, v, [1.0, 0.0, 0.0,  0.0, 0.1, 0.0]);
        AssertSimplex(s, v, 2, 9.900990e-03, 9.900990e-02, 0.000000e+00, Tol12);

        s.NVrtx = 2;
        Run(s, v, [-1.0, -3.0, 0.0,  -1.0, 1.0, 0.0]);
        AssertSimplex(s, v, 2, -1.000000e+00, 0.000000e+00, 0.000000e+00, Tol12);
    }

    // Upstream: subalg_2simplex_tets_v1
    [Fact]
    public void Should_MatchUpstream_When_Subalg2SimplexTetsV1()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 3;
        Run(s, v, [2.0, 2.0, 0.0,  2.0, -2.0, 0.0,  1.0, 0.0, 0.0]);
        AssertSimplex(s, v, 1, 1.000000e+00, 0.000000e+00, 0.000000e+00, Tol12);

        s.NVrtx = 3;
        Run(s, v, [2.0, -4.0, 1.0,  -2.0, -4.0, 1.0,  0.0, -1.0, 1.0]);
        AssertSimplex(s, v, 1, 0.000000e+00, -1.000000e+00, 1.000000e+00, Tol12);
    }

    // Upstream: subalg_2simplex_tets_v12
    [Fact]
    public void Should_MatchUpstream_When_Subalg2SimplexTetsV12()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 3;
        Run(s, v, [1.0, 1.0, 1.0,  1.0, 0.0, 0.0,  0.0, 1.0, 0.0]);
        AssertSimplex(s, v, 2, 5.000000e-01, 5.000000e-01, 0.000000e+00, Tol12);

        s.NVrtx = 3;
        Run(s, v, [2.0, -4.0, 1.0,  -2.0, -4.0, 1.0,  1.0, 0.0, 1.0]);
        AssertSimplex(s, v, 2, 6.400000e-01, -4.800000e-01, 1.000000e+00, Tol12);

        // Upstream does not reset nvrtx here: it is still 2 from the previous call, so this
        // runs S1D on vertices 0 and 1 and vertex 2 is ignored.
        Run(s, v, [2.0, -4.0, 1.0,  -2.0, -4.0, 1.0,  1.0, 1.0, 1.0]);
        AssertSimplex(s, v, 2, 0.000000e+00, -4.000000e+00, 1.000000e+00, Tol12);

        // Upstream does not reset nvrtx here: it is still 2 from the previous call, so this
        // runs S1D on vertices 0 and 1 and vertex 2 is ignored.
        Run(s, v, [2.0, -4.0, 1.0,  -2.0, -4.0, 1.0,  -1.0, 0.0, 1.0]);
        AssertSimplex(s, v, 2, 0.000000e+00, -4.000000e+00, 1.000000e+00, Tol12);
    }

    // Upstream: subalg_2simplex_tets_v13
    [Fact]
    public void Should_MatchUpstream_When_Subalg2SimplexTetsV13()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        // Upstream sets nvrtx = 2 while writing three vertices, so S1D runs on vertices 0 and 1.
        s.NVrtx = 2;
        Run(s, v, [1.0, 0.0, 0.0,  1.0, 1.0, 1.0,  0.0, 1.0, 0.0]);
        Assert.Equal(2, s.NVrtx);
    }

    // Upstream: subalg_2simplex_tets_v123
    [Fact]
    public void Should_MatchUpstream_When_Subalg2SimplexTetsV123()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 3;
        Run(s, v, [1.0, 0.0, 1.0,  -1.0, 0.0, 1.0,  0.0, -1.0, 1.0]);
        Assert.Equal(3, s.NVrtx);

        s.NVrtx = 3;
        Run(s, v, [4.0, -3.0, 1.0,  -4.0, -3.0, 1.0,  1.0, 1.0, 1.0]);
        Assert.Equal(3, s.NVrtx);

        s.NVrtx = 3;
        Run(s, v, [2.0, -4.0, 1.0,  -2.0, -4.0, 1.0,  0.0, 1.0, 1.0]);
        Assert.Equal(3, s.NVrtx);
    }

    // Upstream: subalg_3simplex_tets_v1
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV1()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [1.0, 0.0, 1.0,  -1.0, 0.0, 1.0,  0.0, -1.0, 1.0,  0.0, 0.0, 0.5]);
        AssertSimplex(s, v, 1, 0.0, 0.0, 0.5, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1.0, -1.0, -2.0,  -1.0, -1.0, -2.0,  0.0, 1.0, -2.0,  0.0, 0.0, -1.0]);
        AssertSimplex(s, v, 1, 0.0, 0.0, -1.0, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v12
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV12()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [-3.0, 0.0, -1000000,  -2.0, 0.0, -1000000,  -1.0, 0.0, -1000000,  -2.0, 0.0, 0]);
        AssertSimplex(s, v, 2, -1.99999999, 0.0, -1.99999999e-06, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1.0, -1.0, 0.5,  1.0, 1.0, 0.5,  1.0, 0.0, 0.0,  0.0, 0.0, 1.0]);
        AssertSimplex(s, v, 2, 0.5, 0.0, 0.5, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-7.0, 0.0, -2.0,  7.0, 0.0, -2.0,  0.0, 1.0, -1.5,  -2.0, 0.5, 0.0]);
        AssertSimplex(s, v, 2, -0.0733137829, 0.3929618768, -0.4281524926, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-2.0, 0.0, -2.0,  2.0, 0.0, -2.0,  0.0, 1.0, -1.5,  -0.25, 0.2, 0.2]);
        AssertSimplex(s, v, 2, -0.014080965551923591, 0.17902941916017101, -0.030676389238119162, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-2.0, 0.0, -2.0,  2.0, 0.0, -2.0,  0.0, 1.0, -1.5,  0.25, 0.2, 0.2]);
        AssertSimplex(s, v, 2, 0.014080965551923591, 0.17902941916017101, -0.030676389238119162, Tol3);

        s.NVrtx = 4;
        Run(s, v, [5.0, -3.0, -1.0,  -5.0, -3.0, -1.0,  0.0, 3.0, -1.0,  0.0, -1.0, 0.0]);
        AssertSimplex(s, v, 2, 0.0, -0.058823529411764719, -0.23529411764705882, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1.0, -5.0, -0.1,  -5.0, -5.0, -0.1,  0.0, 1.0, -1.0,  0.15, -0.5, -0.1]);
        AssertSimplex(s, v, 2, 0.11678832116788321, -0.16788321167883213, -0.29927007299270075, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2.5, 0.2, -10,  -5000, 0.2, -10,  -1.0, -0.1, -10,  -0.5, 0.15, 1.0]);
        AssertSimplex(s, v, 2, -0.21171708236380071, 0.15480471529393666, -0.057037364666064239, Tol3);

        s.NVrtx = 4;
        Run(s, v, [3.1, 0.2, -10,  -1000, 0.2, -10,  2.1, -0.1, -10,  -0.22, 0.15, 1.0]);
        Assert.Equal(2, s.NVrtx);

        s.NVrtx = 4;
        Run(s, v, [4.5, 0.2, -10,  -2.5, -0.2, -10,  0.5, -0.1, -10,  1.5, 0.15, 1.0]);
        AssertSimplex(s, v, 2, 1.0025615782e+00, 1.0647413809e-01, -3.6795566008e-01, Tol3);
        // Upstream repeats the three v asserts after the nvrtx assert.
        AssertV(v, 1.0025615782e+00, 1.0647413809e-01, -3.6795566008e-01, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2.5, 0.2, -10,  -4.5, -0.2, -10,  0.5, -0.1, -10,  -1.5, 0.15, 1.0]);
        AssertSimplex(s, v, 2, -1.0038776664, 0.15620152, -0.364336417, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2, 2, -4,  -2, 2, -4,  0, -2, -4,  0, 1, 1]);
        AssertSimplex(s, v, 2, 0.0, 0.29411764705882359, -0.17647058823529416, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2, 2, -3,  -2, 2, -3,  0, -2, -3,  0, 1, -2.9]);
        AssertSimplex(s, v, 2, 0.0, 0.09766925638179802, -2.9300776914539401, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-1, 5, -5,  1, -2, -5,  -3, -2, -5,  -1, 2, -4.9]);
        AssertSimplex(s, v, 2, -0.049475262368815498, 0.098950524737630996, -4.947526236881559, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1, 5, -5,  3, -2, -5,  -1, -2, -5,  1, 2, -4.9]);
        AssertSimplex(s, v, 2, 0.049475262368815498, 0.098950524737630996, -4.9475262368815596, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v13
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV13()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [-1.0, -10.0, -1000000,  0.0, -10.0, -1000000,  1.0, -9.0, -1000000,  0.0, -10.0, 10]);
        AssertSimplex(s, v, 2, 9.999910000e-06, -9.99999, -9.99988e-06, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1.0, -1.0, 0.5,  1.0, 0.0, 0.0,  1.0, 1.0, 0.5,  0.0, 0.0, 1.0]);
        AssertSimplex(s, v, 2, 0.5, 0.0, 0.5, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v14
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV14()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [7.0, 0.0, -1000000,  8.0, 0.0, -1000000,  9.0, 0.0, -1000000,  8.0, 0.0, 0]);
        AssertSimplex(s, v, 2, 7.99999999, 0.0, -7.99999999e-06, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1.0, 0.0, 0.0,  1.0, 1.0, 0.5,  1.0, -1.0, 0.5,  0.0, 0.0, 1.0]);
        AssertSimplex(s, v, 2, 0.5, 0.0, 0.5, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v123
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV123()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [-3.0, -10.0, -1000000,  -2.0, -10.0, -1000000,  1000.0, -10.0, 0,  -2.0, -10.0, 0]);
        // Upstream asserts no nvrtx for this case.
        AssertV(v, 0, -10, 0, Tol3);

        s.NVrtx = 4;
        Run(s, v, [10, 10, 10,  -1.0, 1.0, 1.0,  1.0, -1.0, 1.0,  1.0, 1.0, 0.0]);
        AssertSimplex(s, v, 3, 0.3333333333333333, 0.3333333333333333, 0.6666666666666666, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v124
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV124()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [-1.0, 1.0, 1.0,  10, 10, 10,  1.0, -1.0, 1.0,  1.0, 1.0, 0.0]);
        AssertSimplex(s, v, 3, 0.3333333333333333, 0.3333333333333333, 0.6666666666666666, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-2.0, 0.0, -2.0,  2.0, 0.0, -2.0,  0.0, 1.0, -1.5,  0.0, 1.0, 0.0]);
        AssertSimplex(s, v, 3, 0.0, 0.800000000000, -0.40000000000, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-5.0, -5.0, -0.1,  5.0, -3.0, -0.1,  0.0, 3.0, -1.0,  -0.3, -1.0, 0.0]);
        Assert.Equal(3, s.NVrtx);

        s.NVrtx = 4;
        Run(s, v, [-5.0, -5.0, -0.1,  5.0, -3.0, -0.1,  0.0, 3.0, -1.0,  0.3, -1.0, 0.0]);
        AssertSimplex(s, v, 3, 0.052826334609174221, -0.06327154167962456, -0.2689340671012505, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2.0, -5.0, -0.1,  -5.0, -5.0, -0.1,  0.0, 1.0, -1.0,  0.3, -0.4, -0.1]);
        AssertSimplex(s, v, 3, 0.14219589627767243, -0.16383440223297041, -0.30225214667717809, Tol3);

        s.NVrtx = 4;
        Run(s, v, [3.1, 0.2, -10,  -1000, 0.2, -10,  2.1, -0.1, -10,  -0.1, 0.15, 1.0]);
        AssertSimplex(s, v, 3, 3.8091191626003488e-05, 0.12723727709472699, -0.0028841380592822302, Tol3);

        s.NVrtx = 4;
        Run(s, v, [3.1, 0.2, -10,  -1000, 0.2, -10,  2.1, -0.1, -10,  -0.3, 0.15, 1.0]);
        AssertSimplex(s, v, 3, -0.04148884032254542, 0.13829613440848473, -0.01219520457965729, Tol3);

        s.NVrtx = 4;
        Run(s, v, [10, 2, -4,  -10, 2, -4,  0, -2, -4,  0.02, 0.12, 0.2]);
        AssertSimplex(s, v, 3, 0.00752917555, 0.01882293888, -0.0095369557, Tol3);

        s.NVrtx = 4;
        Run(s, v, [10, 2, -4,  -10, 2, -4,  0, -2, -4,  -0.02, 0.12, 0.2]);
        AssertSimplex(s, v, 3, -0.0075291755, 0.018822938888191747, -0.0095369557033504852, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2, 2, -3,  -2, 2, -3,  0, -2, -3,  0.3, 0.4, -2.9]);
        Assert.Equal(3, s.NVrtx);

        s.NVrtx = 4;
        Run(s, v, [1.25, 5, -5,  -3.25, -2, -5,  -0.75, -2, -5,  1.25, 1, -4.9]);
        AssertSimplex(s, v, 3, 0.0, 0.16426193118756879, -4.927857935627081, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2, 2, -3,  -2, 2, -3,  0, -2, -3,  -0.3, 0.4, -2.9]);
        AssertSimplex(s, v, 3, -0.1944751381215, 0.09723756906077, -2.91712707182, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-1.25, 5, -5,  -3.25, -2, -5,  -0.75, -2, -5,  1.25, 1, -4.9]);
        AssertSimplex(s, v, 3, -0.0, 0.16426193118756879, -4.927857935627, Tol3);

        s.NVrtx = 4;
        Run(s, v, [2, 2, -3,  -2, 2, -3,  -0, -2, -3,  0.5, 0.25, -2.9]);
        AssertSimplex(s, v, 3, 0.17997644287396949, 0.089988221436984747, -2.92461719670, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v134
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV134()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [-1.0, -10.0, -1000000,  2.0, -10.0, -1000000,  5.0, -11.0, -10,  0.0, -10.0, 10]);
        AssertSimplex(s, v, 3, 0.0, -10.0, 0.0, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-17.0, 1.0, -2.0,  7.0, 1.0, -2.0,  0.0, 4.0, 0.0,  -1.0, 3.0, 1.0]);
        AssertSimplex(s, v, 3, 0.0000000000e+00, 1.6153846154e+00, -1.076923e+00, Tol3);

        s.NVrtx = 4;
        Run(s, v, [-1.0, 1.0, 1.0,  1.0, -1.0, 1.0,  10, 10, 10,  1.0, 1.0, 0.0]);
        AssertSimplex(s, v, 3, 0.33333333333, 0.33333333333, 0.66666666666, Tol3);
    }

    // Upstream: subalg_3simplex_tets_v1234
    [Fact]
    public void Should_MatchUpstream_When_Subalg3SimplexTetsV1234()
    {
        var s = new GkSimplex();
        double[] v = [1, 1, 1];
        s.NVrtx = 4;
        Run(s, v, [1.0, 1.0, -1.0,  -1.0, 1.0, -1.0,  0.0, -1.0, -1.0,  0.0, 0.0, 1.0]);
        AssertSimplex(s, v, 4, 0.0, 0.0, 0.0, Tol3);

        s.NVrtx = 4;
        Run(s, v, [1.0, -1.0, -2.0,  -1.0, -1.0, -2.0,  0.0, 1.0, -2.0,  0.0, 0.0, 1.0]);
        AssertSimplex(s, v, 4, 0.0, 0.0, 0.0, Tol3);
    }

    // Upstream: HFF1_test (p stays (1, 1, 1), q changes per case)
    [Theory]
    [InlineData(2.0, 2.0, 2.0, false)]
    [InlineData(1.0, 1.0, 1.0, false)]
    [InlineData(-1.0, -1.0, -1.0, true)]
    [InlineData(2.0, 2.0, 0.0, false)]
    public void Should_MatchUpstream_When_Hff1Test(double qx, double qy, double qz, bool expected)
    {
        Assert.Equal(expected, OpenGjk.Hff1([1.0, 1.0, 1.0], [qx, qy, qz]));
    }

    // Upstream: HFF2_test (p stays (1, 0, 0); q and r as left by the preceding assignments)
    [Theory]
    [InlineData(0.0, 1.0, 0.0, 1.0, 1.0, 1.0, true)]
    [InlineData(0.0, 1.0, 0.0, -1.0, -1.0, -1.0, false)]
    [InlineData(0.0, 1.0, 0.0, 0.5, 0.5, 0.5, false)]
    [InlineData(0.0, 1.0, 0.0, 0.5, 0.5, 0.0, false)]
    [InlineData(0.0, 1.0, 0.0, 0.25, 0.0, 0.0, false)]
    [InlineData(0.0, 1.0, 0.0, 0.0, 0.25, 0.0, false)]
    [InlineData(0.0, 1.0, 0.0, 100000.0, 100000.0, 0.0, true)]
    [InlineData(1000.0, 0.0, 0.0, 100000.0, 0.0, 0.0, false)]
    [InlineData(100000.0, 0.0, 0.0, 100000.0, 0.0, 0.0, false)]
    [InlineData(100000.0, 0.0, 0.0, 1000.0, 0.0, 0.0, false)]
    [InlineData(-1.0, -1.0, -1.0, 0.0, 1.0, 0.0, false)]
    public void Should_MatchUpstream_When_Hff2Test(double qx, double qy, double qz, double rx, double ry, double rz, bool expected)
    {
        Assert.Equal(expected, OpenGjk.Hff2([1.0, 0.0, 0.0], [qx, qy, qz], [rx, ry, rz]));
    }

    // Upstream: HFF3_test (p, q, r as left by the preceding assignments)
    [Theory]
    [InlineData(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, true)]
    [InlineData(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, true)]
    [InlineData(1.0, 0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0, true)]
    [InlineData(1.0, 0.0, -1.0, 0.0, 1.0, -1.0, 1.0, 1.0, 1.0, false)]
    public void Should_MatchUpstream_When_Hff3Test(
        double px, double py, double pz, double qx, double qy, double qz, double rx, double ry, double rz, bool expected)
    {
        Assert.Equal(expected, OpenGjk.Hff3([px, py, pz], [qx, qy, qz], [rx, ry, rz]));
    }

    // Upstream: scalar/examples/c userP.dat and userQ.dat. The expected values are the full
    // doubles printed in scalar/examples/python_ctypes/README.md for the same bodies; an exact
    // rational computation of the closest point of conv(userP) to the origin (userQ is -userP)
    // reproduces them to within 2e-16. The 1e-10 distance tolerance sits just above GJK's
    // relative stopping bound (1e4 * DBL_EPSILON, about 8e-12 at this distance); the witness
    // points get 1e-9.
    [Fact]
    public void Should_MatchUpstreamExample_When_UserPAndUserQAreQueried()
    {
        double[] userP =
        [
            0.0, 5.5, 0.0,
            2.3, 1.0, -2.0,
            8.1, 4.0, 2.4,
            4.3, 5.0, 2.2,
            2.5, 1.0, 2.3,
            7.1, 1.0, 2.4,
            1.0, 1.5, 0.3,
            3.3, 0.5, 0.3,
            6.0, 1.4, 0.2,
        ];
        double[] userQ =
        [
            -0.0, -5.5, 0.0,
            -2.3, -1.0, 2.0,
            -8.1, -4.0, -2.4,
            -4.3, -5.0, -2.2,
            -2.5, -1.0, -2.3,
            -7.1, -1.0, -2.4,
            -1.0, -1.5, -0.3,
            -3.3, -0.5, -0.3,
            -6.0, -1.4, -0.2,
        ];
        double[] closestP = new double[3];
        double[] closestQ = new double[3];

        double distance = OpenGjk.ComputeMinimumDistance(userP, userQ, closestP, closestQ);

        Assert.Equal(3.653649722294501, distance, 1e-10);
        Assert.Equal(3.653649722294501, OpenGjk.ComputeMinimumDistance(userP, userQ), 1e-10);
        double[] witness = [1.0251728907330566, 1.4903181189488242, 0.2554633471645919];
        for (int i = 0; i < 3; i++)
        {
            Assert.Equal(witness[i], closestP[i], 1e-9);
            Assert.Equal(-witness[i], closestQ[i], 1e-9);
        }
    }

    private static void Run(GkSimplex s, double[] v, double[] vertices)
    {
        for (int i = 0; i < vertices.Length / 3; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                s.Vrtx[i, j] = vertices[3 * i + j];
            }
        }

        OpenGjk.SubAlgorithm(s, v);
    }

    private static void AssertSimplex(GkSimplex s, double[] v, int nvrtx, double x, double y, double z, double tol)
    {
        Assert.Equal(nvrtx, s.NVrtx);
        AssertV(v, x, y, z, tol);
    }

    private static void AssertV(double[] v, double x, double y, double z, double tol)
    {
        AssertNear(x, v[0], tol);
        AssertNear(y, v[1], tol);
        AssertNear(z, v[2], tol);
    }

    // Same rule as cmocka's assert_float_equal (absolute tol, else relative FLT_EPSILON), but
    // evaluated in double instead of after rounding both sides to float, so slightly tighter.
    private static void AssertNear(double expected, double actual, double tol)
    {
        double diff = Math.Abs(actual - expected);
        double relative = Math.Max(Math.Abs(actual), Math.Abs(expected)) * FltEpsilon;
        Assert.True(diff <= tol || diff <= relative,
            $"Expected {expected:R} within max({tol:R}, {relative:R}), got {actual:R}.");
    }
}
