using OpenGJKSharp.Shapes;
using System.Numerics;

namespace OpenGJKSharp.Tests;

/// <summary>
/// Scaling both bodies and their positions by k must scale distances and depths by k and keep
/// the collide/separate verdict. GJK used to stop on tolerances meant for unit-sized bodies, so
/// small overlapping bodies came out as separated by a tiny positive distance.
/// </summary>
public class ScaleInvarianceTests
{
    // Pairs closer to touching than this (at scale 1, bodies about unit size) are skipped: their
    // verdict at a smaller scale is decided by float rounding of the inputs, not by GJK.
    private const double _clearMargin = 0.02;

    // Below 1e-5 float rounding of the shapes' support points, not GJK, decides close verdicts
    // (rotated boxes first, see the box tolerance below).
    private static readonly double[] _floatScales = [1, 1e-2, 1e-3, 1e-4, 1e-5];

    // Below about 1e-9 the absolute convergence tolerance of EPA limits the depth.
    private static readonly double[] _doubleScales = [1, 1e-3, 1e-6, 1e-9];

    [Theory]
    [InlineData(3e-4f)]
    [InlineData(1e-4f)]
    public void Should_ReportZeroDistance_When_SmallSpheresOverlapDeeply(float radius)
    {
        var a = new Sphere(Vector3.Zero, radius);
        var b = new Sphere(Vector3.Normalize(new Vector3(1, 2, 3)) * 1.5f * radius, radius);

        Assert.True(OpenGjk.HasCollision(a, b));
        Assert.Equal(0.0, OpenGjk.ComputeMinimumDistance(a, b));
        Assert.True(OpenGjk.TryGetPenetration(a, b, out double depth, out _));
        Assert.Equal(0.5, depth / radius, 4);
        Assert.Equal(-depth, OpenGjk.ComputeCollisionInformation(a, b, out _));
    }

    [Fact]
    public void Should_ReportZeroDistance_When_BoxContainsTinyBox()
    {
        // The simplex passes within rounding noise of the origin here, which also stopped GJK
        // short of the zero result at unit size.
        var a = new Box(Vector3.Zero, Vector3.One);
        var b = new Box(Vector3.Zero, new Vector3(1e-12f));

        Assert.Equal(0.0, OpenGjk.ComputeMinimumDistance(a, b));
        Assert.True(OpenGjk.TryGetPenetration(a, b, out double depth, out _));
        Assert.Equal(1.0, depth, 6);
    }

    [Fact]
    public void Should_ReportZeroDistance_When_TinyDoubleCubesOverlap()
    {
        const double size = 1e-7;
        double[] a = Cube(0, size);
        double[] b = Cube(0.75 * size, size);

        Assert.True(OpenGjk.HasCollision(a, b, 0));
        Assert.Equal(0.0, OpenGjk.ComputeMinimumDistance(a, b));
        Assert.True(OpenGjk.TryGetPenetration(a, b, new double[3], out double depth));
        Assert.Equal(0.25, depth / size, 9);
    }

    [Fact]
    public void Should_ReportZeroDistance_When_OverlappingSpheresAreFarFromOrigin()
    {
        // At 1e3 the float support points sit on a grid shared by both shapes, so simplex edges
        // often pass through the origin up to rounding: the same early stop at unit size.
        var random = new Random(20261223);
        var offset = new Vector3(1e3f);

        for (int i = 0; i < 300; i++)
        {
            float radiusA = (float)Uniform(random, 0.3, 1);
            float radiusB = (float)Uniform(random, 0.3, 1);
            Vector3 center = RandomDirection(random) * (float)Uniform(random, 0, 0.9 * (radiusA + radiusB));
            var a = new Sphere(offset, radiusA);
            var b = new Sphere(offset + center, radiusB);

            Assert.Equal(0.0, OpenGjk.ComputeMinimumDistance(a, b));
            Assert.True(OpenGjk.TryGetPenetration(a, b, out double depth, out _));

            // About the square root of the float spacing at 1e3 over the radius (measured
            // largest deviation 3.4e-3).
            Assert.Equal(radiusA + radiusB - center.Length(), depth, 1e-2);
        }
    }

    [Theory]
    [InlineData("sphere", 2e-3, 0)]
    [InlineData("capsule", 2e-3, 0)]
    [InlineData("box", 0, 2e-7)]
    public void Should_ScaleDistanceAndDepth_When_ShapesAreScaledDown(string kind, double depthTolerance, double absoluteError)
    {
        // Allowed deviation of result / scale from the result at scale 1, for bodies of about
        // unit size: 2e-6 covers the float rounding of the scaled inputs (largest measured
        // 5.5e-7). EPA stops on its iteration budget for curved shapes, so their depth also
        // carries a relative error that changes with any rounding, scale 1 included (largest
        // measured 8.5e-4). On .NET Core, rotated boxes add a constant absolute error, since
        // Vector3.Transform with a quaternion rounds to about 1e-7 whatever the length of the
        // vector (measured 1.0e-7 at every scale), so their allowance grows as 1 / scale.
        var random = new Random(20261222);
        var workspace = new GjkWorkspace();

        for (int i = 0; i < 150; i++)
        {
            Func<double, ISupportMappable[]> pair = RandomPair(random, kind);
            ISupportMappable[] unit = pair(1);
            double distance1 = OpenGjk.ComputeMinimumDistance(unit[0], unit[1], workspace);
            bool overlap1 = OpenGjk.TryGetPenetration(unit[0], unit[1], workspace, out double depth1, out _);
            bool overlaps = overlap1 && depth1 > _clearMargin;
            if (!overlaps && distance1 <= _clearMargin)
            {
                continue;
            }

            foreach (double scale in _floatScales)
            {
                ISupportMappable[] scaled = pair(scale);
                double distance = OpenGjk.ComputeMinimumDistance(scaled[0], scaled[1], workspace);
                bool overlap = OpenGjk.TryGetPenetration(scaled[0], scaled[1], workspace, out double depth, out _);

                Assert.Equal(overlaps, OpenGjk.HasCollision(scaled[0], scaled[1], workspace, 0));
                Assert.Equal(overlaps, overlap);
                if (overlaps)
                {
                    Assert.Equal(0.0, distance);
                }

                double deviation = overlaps ? depth / scale - depth1 : distance / scale - distance1;
                double allowed = 2e-6 + (overlaps ? depthTolerance * depth1 : 0) + absoluteError / scale;
                Assert.True(Math.Abs(deviation) <= allowed, $"{kind} pair {i} at scale {scale}: deviation {deviation:G3}");
            }
        }
    }

    [Fact]
    public void Should_ScaleDistanceAndDepth_When_DoubleCoordinatesAreScaledDown()
    {
        var random = new Random(20261224);
        var workspace = new GjkWorkspace();
        double[] normal = new double[3];

        for (int i = 0; i < 150; i++)
        {
            double[] a = RandomCloud(random, 4 + random.Next(9), Uniform(random, 0.3, 1), Vector3.Zero);
            double[] b = RandomCloud(random, 4 + random.Next(9), Uniform(random, 0.3, 1), RandomDirection(random) * (float)Uniform(random, 0, 1.6));
            double distance1 = OpenGjk.ComputeMinimumDistance(a, b, workspace);
            bool overlap1 = OpenGjk.TryGetPenetration(a, b, workspace, normal, out double depth1);
            bool overlaps = overlap1 && depth1 > _clearMargin;
            if (!overlaps && distance1 <= _clearMargin)
            {
                continue;
            }

            foreach (double scale in _doubleScales)
            {
                double[] scaledA = Array.ConvertAll(a, x => x * scale);
                double[] scaledB = Array.ConvertAll(b, x => x * scale);
                double distance = OpenGjk.ComputeMinimumDistance(scaledA, scaledB, workspace);
                bool overlap = OpenGjk.TryGetPenetration(scaledA, scaledB, workspace, normal, out double depth);

                Assert.Equal(overlaps, OpenGjk.HasCollision(scaledA, scaledB, workspace, 0));
                Assert.Equal(overlaps, overlap);
                if (overlaps)
                {
                    Assert.Equal(0.0, distance);
                }

                // Only double rounding is left (largest measured deviation 4.4e-16).
                double deviation = overlaps ? depth / scale - depth1 : distance / scale - distance1;
                Assert.True(Math.Abs(deviation) <= 1e-13, $"pair {i} at scale {scale}: deviation {deviation:G3}");
            }
        }
    }

    private static Func<double, ISupportMappable[]> RandomPair(Random random, string kind)
    {
        switch (kind)
        {
            case "sphere":
            {
                float radiusA = (float)Uniform(random, 0.3, 1);
                float radiusB = (float)Uniform(random, 0.3, 1);
                Vector3 center = RandomDirection(random) * (float)Uniform(random, 0, 1.4 * (radiusA + radiusB));
                return scale => [new Sphere(Vector3.Zero, radiusA * (float)scale), new Sphere(center * (float)scale, radiusB * (float)scale)];
            }
            case "capsule":
            {
                Vector3 axisA = RandomDirection(random) * (float)Uniform(random, 0.1, 0.8);
                Vector3 axisB = RandomDirection(random) * (float)Uniform(random, 0.1, 0.8);
                float radiusA = (float)Uniform(random, 0.2, 0.6);
                float radiusB = (float)Uniform(random, 0.2, 0.6);
                Vector3 center = RandomDirection(random) * (float)Uniform(random, 0, 1.3 * (radiusA + radiusB + axisA.Length() + axisB.Length()));
                return scale =>
                [
                    new Capsule(-axisA * (float)scale, axisA * (float)scale, radiusA * (float)scale),
                    new Capsule((center - axisB) * (float)scale, (center + axisB) * (float)scale, radiusB * (float)scale),
                ];
            }
            default:
            {
                Vector3 halfA = RandomHalfExtents(random);
                Vector3 halfB = RandomHalfExtents(random);
                Quaternion rotationA = RandomRotation(random);
                Quaternion rotationB = RandomRotation(random);
                Vector3 center = RandomDirection(random) * (float)Uniform(random, 0, 1.2 * (halfA.Length() + halfB.Length()));
                return scale =>
                [
                    new Box(Vector3.Zero, halfA * (float)scale, rotationA),
                    new Box(center * (float)scale, halfB * (float)scale, rotationB),
                ];
            }
        }
    }

    private static double[] RandomCloud(Random random, int count, double radius, Vector3 center)
    {
        var coordinates = new double[3 * count];
        for (int i = 0; i < count; i++)
        {
            Vector3 direction = RandomDirection(random);
            double length = radius * Math.Pow(random.NextDouble(), 0.3);
            coordinates[3 * i] = center.X + direction.X * length;
            coordinates[3 * i + 1] = center.Y + direction.Y * length;
            coordinates[3 * i + 2] = center.Z + direction.Z * length;
        }

        return coordinates;
    }

    private static double[] Cube(double x, double size)
    {
        var coordinates = new double[24];
        for (int i = 0; i < 8; i++)
        {
            coordinates[3 * i] = x + ((i & 1) != 0 ? size : 0);
            coordinates[3 * i + 1] = (i & 2) != 0 ? size : 0;
            coordinates[3 * i + 2] = (i & 4) != 0 ? size : 0;
        }

        return coordinates;
    }

    private static Vector3 RandomHalfExtents(Random random)
    {
        return new Vector3((float)Uniform(random, 0.2, 1), (float)Uniform(random, 0.2, 1), (float)Uniform(random, 0.2, 1));
    }

    private static Quaternion RandomRotation(Random random)
    {
        return Quaternion.Normalize(new Quaternion(
            (float)Uniform(random, -1, 1), (float)Uniform(random, -1, 1), (float)Uniform(random, -1, 1), (float)Uniform(random, -1, 1)));
    }

    private static Vector3 RandomDirection(Random random)
    {
        while (true)
        {
            var v = new Vector3((float)Uniform(random, -1, 1), (float)Uniform(random, -1, 1), (float)Uniform(random, -1, 1));
            float length = v.Length();
            if (length > 0.1f && length <= 1)
            {
                return v / length;
            }
        }
    }

    private static double Uniform(Random random, double min, double max)
    {
        return min + (max - min) * random.NextDouble();
    }
}
