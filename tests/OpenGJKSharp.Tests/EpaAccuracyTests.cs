using OpenGJKSharp.Shapes;
using System.Numerics;

namespace OpenGJKSharp.Tests;

public class EpaAccuracyTests
{
    [Theory]
    [InlineData(0.1)]
    [InlineData(0.5)]
    [InlineData(1.0)]
    [InlineData(1.5)]
    [InlineData(1.7)]
    [InlineData(1.9)]
    [InlineData(1.99)]
    public void Should_ReportAccurateDepth_When_SpheresOverlapDeeply(double overlap)
    {
        // Two unit spheres whose centers are (2 - overlap) apart: the analytic penetration
        // depth is exactly the overlap. This used to be underestimated by up to 5.6% because
        // the polytope can never resolve a curved surface within its iteration budget.
        var a = new Sphere(Vector3.Zero, 1f);
        var b = new Sphere(new Vector3((float)(2.0 - overlap), 0, 0), 1f);

        double depth = -OpenGjk.ComputeCollisionInformation(a, b, out Vector3 normal);

        Assert.True(Math.Abs(depth - overlap) / overlap < 0.01,
            $"expected depth {overlap}, got {depth} ({(depth - overlap) / overlap * 100:F2}%)");
        Assert.Equal(1.0, normal.Length(), 4);
    }

    [Fact]
    public void Should_ReportExactDepth_When_SpheresAreConcentric()
    {
        // The deepest possible case: identical concentric spheres, depth = 2 * radius.
        Assert.Equal(2.0, -OpenGjk.ComputeCollisionInformation(
            new Sphere(Vector3.Zero, 1f), new Sphere(Vector3.Zero, 1f), out _), 4);

        // A small sphere fully inside a large one: depth = r1 + r2.
        Assert.Equal(3.0, -OpenGjk.ComputeCollisionInformation(
            new Sphere(Vector3.Zero, 1f), new Sphere(Vector3.Zero, 2f), out _), 4);
    }

    [Theory]
    [InlineData(0.1)]
    [InlineData(1.0)]
    [InlineData(1.9)]
    [InlineData(2.0)]
    public void Should_StayExact_When_BoxesOverlap(double overlap)
    {
        // A polytope is resolved exactly by EPA, so this must not regress at all.
        var a = new Box(Vector3.Zero, new Vector3(1, 1, 1));
        var b = new Box(new Vector3((float)(2.0 - overlap), 0, 0), new Vector3(1, 1, 1));

        Assert.Equal(overlap, -OpenGjk.ComputeCollisionInformation(a, b, out _), 5);
    }

    [Fact]
    public void Should_NeverUnderestimate_When_SphereDepthIsKnownAnalytically()
    {
        // The reported depth is an upper bound on the true one: a solver that pushes bodies
        // apart by it always resolves the penetration, which underestimating never guarantees.
        var random = new Random(20260807);

        for (int i = 0; i < 300; i++)
        {
            float radiusA = 0.5f + (float)random.NextDouble() * 2;
            float radiusB = 0.5f + (float)random.NextDouble() * 2;
            var direction = new Vector3(
                (float)(random.NextDouble() * 2 - 1),
                (float)(random.NextDouble() * 2 - 1),
                (float)(random.NextDouble() * 2 - 1));
            if (direction.LengthSquared() <= 0)
            {
                direction = Vector3.UnitX;
            }

            // Center distance somewhere inside the overlapping range.
            float centerDistance = (float)(random.NextDouble() * (radiusA + radiusB));
            Vector3 center = Vector3.Normalize(direction) * centerDistance;

            var a = new Sphere(Vector3.Zero, radiusA);
            var b = new Sphere(center, radiusB);
            double expected = radiusA + radiusB - (b.Center - a.Center).Length();

            double depth = -OpenGjk.ComputeCollisionInformation(a, b, out _);

            Assert.True(depth >= expected - 1e-4,
                $"depth {depth} underestimates the analytic {expected}");
            Assert.True(depth <= expected * 1.02 + 1e-4,
                $"depth {depth} overestimates the analytic {expected}");
        }
    }

    [Fact]
    public void Should_KeepDepthConsistentWithShapes_When_CapsulesCross()
    {
        // Crossed capsules: axes 1 apart, radii 0.5 + 0.5, so the depth is exactly 1.
        var a = new Capsule(new Vector3(-2, 0, 0), new Vector3(2, 0, 0), 0.5f);
        var b = new Capsule(new Vector3(0, -2, 0), new Vector3(0, 2, 0), 0.5f);

        Assert.Equal(1.0, -OpenGjk.ComputeCollisionInformation(a, b, out _), 4);
    }

    [Fact]
    public void Should_MatchSeparateQueries_When_WorkspaceIsReusedForDeepOverlaps()
    {
        // The best-plane bookkeeping lives on the reused EPA buffers, so it must not leak
        // between queries.
        var workspace = new GjkWorkspace();
        var shallow = new Sphere(new Vector3(1.9f, 0, 0), 1f);
        var deep = new Sphere(new Vector3(0.1f, 0, 0), 1f);
        var a = new Sphere(Vector3.Zero, 1f);

        for (int i = 0; i < 5; i++)
        {
            Assert.Equal(
                OpenGjk.ComputeCollisionInformation(a, deep, out _),
                OpenGjk.ComputeCollisionInformation(a, deep, workspace, out _));
            Assert.Equal(
                OpenGjk.ComputeCollisionInformation(a, shallow, out _),
                OpenGjk.ComputeCollisionInformation(a, shallow, workspace, out _));
        }
    }

    // Single-precision support points put the library about 2e-6 off the exact box SDF at these
    // coordinates; the overestimates this guards against were 1e-4 to 0.14.
    private const double _nearTouchingTolerance = 1e-5;

    [Theory]
    // docs/dogfooding/round4.md P2: reported 0.00929 in that round (net8.0).
    [InlineData(-1.0468123f, 1.6842266f, 0.11092628f, 1f, 1.6f, 0.3f, 0.4f, 0.21695663f, 0.23592864f, -0.17743732f, 0.9304749f)]
    // Reported 0.13998 on the net10.0 runtime.
    [InlineData(2.740892f, -0.055128f, -1.4159216f, 0.62685597f, 1.9614557f, 1.549673f, 0.94281435f, 0.43935105f, 0.38597047f, -0.32059392f, 0.74512887f)]
    public void Should_ReportTrueOverlap_When_SphereBarelyTouchesRotatedBox(
        float cx, float cy, float cz, float radius, float hx, float hy, float hz,
        float qx, float qy, float qz, float qw)
    {
        // GJK ended on a sliver tetrahedron around the origin, and the witness computation
        // collapsed it to an edge that no longer enclosed the origin, so EPA started from a
        // polytope with the origin outside and settled on a support plane far from the contact.
        var sphere = new Sphere(new Vector3(cx, cy, cz), radius);
        var box = new Box(Vector3.Zero, new Vector3(hx, hy, hz), new Quaternion(qx, qy, qz, qw));
        double trueOverlap = radius - BoxSignedDistance(box, sphere.Center);

        Assert.True(OpenGjk.TryGetPenetration(sphere, box, out double depth, out _));
        Assert.True(Math.Abs(depth - trueOverlap) <= _nearTouchingTolerance,
            $"depth {depth} vs exact overlap {trueOverlap}");
    }

    [Fact]
    public void Should_NotOverestimateDepth_When_SpheresNearlyTouchBoxes()
    {
        var random = new Random(20261222);
        double[] gaps = [0, 1e-7, 1e-6, -1e-6, 1e-5, -1e-5, 1e-4, -1e-4];
        int hits = 0;

        for (int i = 0; i < 3000; i++)
        {
            var halfExtents = new Vector3(NextFloat(random, 0.1, 2.1), NextFloat(random, 0.1, 2.1), NextFloat(random, 0.1, 2.1));
            var orientation = new Quaternion(NextFloat(random, -1, 1), NextFloat(random, -1, 1),
                NextFloat(random, -1, 1), NextFloat(random, -1, 1));
            if (orientation.LengthSquared() < 1e-3f)
            {
                orientation = Quaternion.Identity;
            }

            var box = new Box(Vector3.Zero, halfExtents, orientation);
            float radius = NextFloat(random, 0.2, 2.2);

            // A point outside the box, its closest box point, and the sphere center placed on
            // that line `radius + gap` away from the surface.
            double lx = (random.NextDouble() * 2 - 1) * (halfExtents.X + 2);
            double ly = (random.NextDouble() * 2 - 1) * (halfExtents.Y + 2);
            double lz = (random.NextDouble() * 2 - 1) * (halfExtents.Z + 2);
            double px = Math.Max(-halfExtents.X, Math.Min(halfExtents.X, lx));
            double py = Math.Max(-halfExtents.Y, Math.Min(halfExtents.Y, ly));
            double pz = Math.Max(-halfExtents.Z, Math.Min(halfExtents.Z, lz));
            double outward = Math.Sqrt((lx - px) * (lx - px) + (ly - py) * (ly - py) + (lz - pz) * (lz - pz));
            if (outward < 1e-3)
            {
                continue;
            }

            double scale = (radius + gaps[random.Next(gaps.Length)]) / outward;
            var local = new Vector3((float)(px + (lx - px) * scale), (float)(py + (ly - py) * scale),
                (float)(pz + (lz - pz) * scale));
            var sphere = new Sphere(Vector3.Transform(local, box.Orientation), radius);
            double trueOverlap = radius - BoxSignedDistance(box, sphere.Center);

            if (!OpenGjk.TryGetPenetration(sphere, box, out double depth, out Vector3 normal))
            {
                continue;
            }

            hits++;
            Assert.True(depth <= Math.Max(trueOverlap, 0) + _nearTouchingTolerance,
                $"pose {i}: depth {depth} overestimates the exact overlap {trueOverlap}");

            // Pushing the sphere back by the depth must separate the pair.
            double remaining = radius - BoxSignedDistance(box, sphere.Center - normal * (float)depth);
            Assert.True(remaining <= _nearTouchingTolerance,
                $"pose {i}: still {remaining} deep after moving by depth {depth}");
        }

        Assert.True(hits > 1000, $"only {hits} poses overlapped");
    }

    private static float NextFloat(Random random, double min, double max)
    {
        return (float)(min + random.NextDouble() * (max - min));
    }

    // Exact signed distance from a point to an oriented box, in double precision.
    private static double BoxSignedDistance(Box box, Vector3 point)
    {
        // Rotate into box space by the conjugate orientation: v + 2w(q x v) + 2q x (q x v).
        double qx = -box.Orientation.X, qy = -box.Orientation.Y, qz = -box.Orientation.Z, qw = box.Orientation.W;
        double x = (double)point.X - box.Center.X, y = (double)point.Y - box.Center.Y, z = (double)point.Z - box.Center.Z;
        double tx = 2 * (qy * z - qz * y), ty = 2 * (qz * x - qx * z), tz = 2 * (qx * y - qy * x);
        double dx = Math.Abs(x + qw * tx + (qy * tz - qz * ty)) - box.HalfExtents.X;
        double dy = Math.Abs(y + qw * ty + (qz * tx - qx * tz)) - box.HalfExtents.Y;
        double dz = Math.Abs(z + qw * tz + (qx * ty - qy * tx)) - box.HalfExtents.Z;

        double ox = Math.Max(dx, 0), oy = Math.Max(dy, 0), oz = Math.Max(dz, 0);
        return Math.Sqrt(ox * ox + oy * oy + oz * oz) + Math.Min(Math.Max(dx, Math.Max(dy, dz)), 0);
    }

    [Fact]
    public void Should_ReportDepth_When_BodyIsLargerThanOldClosestFaceLimit()
    {
        // EPA started its closest-face search at 1e10, so every face of this pair was skipped
        // and the result was (true, 0, zero normal).
        Assert.True(OpenGjk.TryGetPenetration(
            new Sphere(Vector3.Zero, 1e11f), new Sphere(Vector3.Zero, 1f), out double depth, out Vector3 normal));

        Assert.Equal(1.0, depth / 1e11, 4);
        Assert.Equal(1.0, normal.Length(), 4);
    }
}
