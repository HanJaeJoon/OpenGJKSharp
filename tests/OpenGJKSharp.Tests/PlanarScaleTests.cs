using System.Numerics;

namespace OpenGJKSharp.Tests;

/// <summary>
/// Flat inputs at large coordinates. Rounding there can let GJK re-add a support point that is
/// already in its simplex, and the zero-area triangle that results used to turn the distance
/// into NaN, which HasCollision read as separated and TryGetPenetration as penetrating.
/// </summary>
public class PlanarScaleTests
{
    private static readonly Vector2[] _point = [new(369.01813f, -124.4987f)];
    private static readonly Vector2[] _segment = [new(453.88358f, 73.21465f), new(193.99345f, -529.2466f)];

    // Distance from the point to the segment, computed in double from the float coordinates.
    private const double _expectedDistance = 0.38956720721353494;

    [Fact]
    public void Should_ReportFiniteDistance_When_PointIsNearSegmentAtLargeScale()
    {
        double distance = OpenGjk.ComputeMinimumDistance(_point, _segment, out Vector2 closestA, out Vector2 closestB);

        Assert.Equal(_expectedDistance, distance, 9);
        Assert.Equal(369.01813f, closestA.X, 3);
        Assert.Equal(-124.4987f, closestA.Y, 3);
        Assert.Equal(368.66043f, closestB.X, 3);
        Assert.Equal(-124.3444f, closestB.Y, 3);
        Assert.False(OpenGjk.HasCollision(_point, _segment));
        Assert.False(OpenGjk.TryGetPenetration(_point, _segment, out double depth, out _));
        Assert.Equal(0, depth);
    }

    [Fact]
    public void Should_ReportFiniteDistance_When_SamePairIsGivenAsVector3OrDoubles()
    {
        Vector3[] a = Array.ConvertAll(_point, p => new Vector3(p, 0));
        Vector3[] b = Array.ConvertAll(_segment, p => new Vector3(p, 0));
        double[] spanA = [_point[0].X, _point[0].Y, 0];
        double[] spanB = [_segment[0].X, _segment[0].Y, 0, _segment[1].X, _segment[1].Y, 0];

        Assert.Equal(_expectedDistance, OpenGjk.ComputeMinimumDistance(a, b), 9);
        Assert.Equal(_expectedDistance, OpenGjk.ComputeMinimumDistance(spanA, spanB), 9);
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(1e2)]
    [InlineData(1e3)]
    public void Should_AgreeAcrossQueries_When_PolygonsAreScaled(double scale)
    {
        var random = new Random(20261222);

        for (int i = 0; i < 4000; i++)
        {
            double radiusA = 0.3 + 0.7 * random.NextDouble();
            double radiusB = 0.3 + 0.7 * random.NextDouble();
            Vector2[] a = RandomPolygon(random, radiusA, 0, 0, scale);
            double angle = 2 * Math.PI * random.NextDouble();
            double offset = 1.4 * (radiusA + radiusB) * random.NextDouble();
            Vector2[] b = RandomPolygon(random, radiusB, offset * Math.Cos(angle), offset * Math.Sin(angle), scale);

            double distance = OpenGjk.ComputeMinimumDistance(a, b);
            bool penetrating = OpenGjk.TryGetPenetration(a, b, out double depth, out _);

            Assert.False(double.IsNaN(distance), $"pair {i}: distance is NaN");
            Assert.True(OpenGjk.HasCollision(a, b) == distance <= 1e-6, $"pair {i}: HasCollision disagrees with distance {distance}");
            Assert.True(penetrating == (distance == 0), $"pair {i}: TryGetPenetration disagrees with distance {distance}");
            Assert.False(double.IsNaN(depth), $"pair {i}: depth is NaN");
        }
    }

    // 1 to 10 points spread over a disk; one or two points make a point or a segment.
    private static Vector2[] RandomPolygon(Random random, double radius, double centerX, double centerY, double scale)
    {
        var points = new Vector2[1 + random.Next(10)];
        for (int i = 0; i < points.Length; i++)
        {
            double angle = 2 * Math.PI * random.NextDouble();
            double r = radius * Math.Sqrt(random.NextDouble());
            points[i] = new Vector2((float)((centerX + r * Math.Cos(angle)) * scale), (float)((centerY + r * Math.Sin(angle)) * scale));
        }

        return points;
    }
}
