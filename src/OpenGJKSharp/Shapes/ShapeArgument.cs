using System.Numerics;
using System.Runtime.CompilerServices;

namespace OpenGJKSharp.Shapes;

/// <summary>
/// Shared constructor-argument validation for the built-in shapes.
/// </summary>
internal static class ShapeArgument
{
    // float.IsFinite is unavailable on netstandard2.0
    public static bool IsFinite(float value)
    {
        return !float.IsNaN(value) && !float.IsInfinity(value);
    }

    public static void EnsureFinite(Vector3 value, string paramName, string description)
    {
        if (!IsFinite(value.X) || !IsFinite(value.Y) || !IsFinite(value.Z))
        {
            throw new ArgumentException($"{description} contains a non-finite coordinate: {value}.", paramName);
        }
    }

    public static void EnsureRotation(Quaternion rotation, string paramName, string description = "Rotation")
    {
        if (!IsFinite(rotation.X) || !IsFinite(rotation.Y)
            || !IsFinite(rotation.Z) || !IsFinite(rotation.W))
        {
            throw new ArgumentException($"{description} contains a non-finite component: {rotation}.", paramName);
        }

        if (rotation.X == 0 && rotation.Y == 0 && rotation.Z == 0 && rotation.W == 0)
        {
            throw new ArgumentException($"{description} must have a non-zero length.", paramName);
        }
    }

    // Quaternion.Normalize squares the components in float, which overflows or underflows
    // for a very long or very short quaternion and yields zero or a non-unit result.
    public static Quaternion Normalize(Quaternion rotation)
    {
        float lengthSquared = rotation.LengthSquared();
        if (lengthSquared >= 1e-30f && IsFinite(lengthSquared))
        {
            return Quaternion.Normalize(rotation);
        }

        double x = rotation.X, y = rotation.Y, z = rotation.Z, w = rotation.W;
        double length = Math.Sqrt(x * x + y * y + z * z + w * w);
        return new Quaternion((float)(x / length), (float)(y / length), (float)(z / length), (float)(w / length));
    }

    // Vector3.Transform(Vector3, Quaternion) has an absolute rounding error of about 1e-8 on
    // recent .NET runtimes, whatever the vector's length: a vector of length 1e-5 comes out
    // 0.3% off and one of length 1e-12 as zero. Search directions get that short near contact,
    // and so do the points of small shapes. This form keeps the error relative.
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Vector3 Rotate(Vector3 value, Quaternion rotation)
    {
        float x2 = rotation.X + rotation.X, y2 = rotation.Y + rotation.Y, z2 = rotation.Z + rotation.Z;
        float wx2 = rotation.W * x2, wy2 = rotation.W * y2, wz2 = rotation.W * z2;
        float xx2 = rotation.X * x2, xy2 = rotation.X * y2, xz2 = rotation.X * z2;
        float yy2 = rotation.Y * y2, yz2 = rotation.Y * z2, zz2 = rotation.Z * z2;

        return new Vector3(
            value.X * (1 - yy2 - zz2) + value.Y * (xy2 - wz2) + value.Z * (xz2 + wy2),
            value.X * (xy2 + wz2) + value.Y * (1 - xx2 - zz2) + value.Z * (yz2 - wx2),
            value.X * (xz2 - wy2) + value.Y * (yz2 + wx2) + value.Z * (1 - xx2 - yy2));
    }

    public static void EnsurePositiveFinite(float value, string paramName, string description)
    {
        if (!IsFinite(value) || value <= 0)
        {
            throw new ArgumentOutOfRangeException(paramName, value, $"{description} must be positive and finite.");
        }
    }
}
