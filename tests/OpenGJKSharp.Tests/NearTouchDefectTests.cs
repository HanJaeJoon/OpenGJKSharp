using System.Numerics;
using OpenGJKSharp.Shapes;

namespace OpenGJKSharp.Tests;

/// <summary>
/// Pairs from dogfooding round 5 that GJK got wrong near contact: a repeated support point at
/// large coordinates (NaN), a thin simplex at small scale taken for a flat one, and an early
/// stop without a separating plane.
/// </summary>
public class NearTouchDefectTests
{
    [Fact]
    public void Should_ReportFiniteDistance_When_HugeRotatedBoxesNearlyTouch()
    {
        var a = new Box(new Vector3(0f, 0f, 0f), new Vector3(398377.88f, 690358.75f, 373283.2f));
        var b = new Box(new Vector3(-403031f, 1770810.6f, 963826.2f), new Vector3(583286.7f, 1452434.5f, 710963.9f),
            new Quaternion(0.2721135f, -0.37540385f, -0.4744869f, 0.7482569f));

        Assert.InRange(OpenGjk.ComputeMinimumDistance(a, b), 1e-3, 1);
        Assert.False(OpenGjk.TryGetPenetration(a, b, out _, out _));
    }

    [Fact]
    public void Should_ReportTrueDepth_When_TinySphereBarelyOverlapsCapsule()
    {
        var a = new Sphere(new Vector3(0f, 0f, 0f), 9.694832E-07f);
        var b = new TransformedShape(
            new Capsule(new Vector3(-5.000856E-07f, 0, 0), new Vector3(5.000856E-07f, 0, 0), 3.5210425E-07f),
            new Quaternion(-0.13855429f, 0.8599673f, 0.42177418f, -0.25172505f),
            new Vector3(1.5019388E-06f, -4.8553466E-07f, -4.1346442E-07f));

        Assert.True(OpenGjk.TryGetPenetration(a, b, out double depth, out _));
        Assert.InRange(depth, 0, 1e-12);
    }

    [Fact]
    public void Should_ReportOverlap_When_SphereShallowlyOverlapsRotatedBox()
    {
        var a = new Sphere(new Vector3(0f, 0f, 0f), 0.5687847f);
        var b = new Box(new Vector3(0.71448725f, 0.62805104f, 0.7546439f), new Vector3(0.54649866f, 0.48560742f, 0.17728916f),
            new Quaternion(-0.5569998f, -0.5480473f, -0.574412f, 0.24381591f));

        Assert.Equal(0, OpenGjk.ComputeMinimumDistance(a, b));
        Assert.True(OpenGjk.TryGetPenetration(a, b, out double depth, out _));
        Assert.InRange(depth, 1.5e-6, 2.7e-6);
    }
}
