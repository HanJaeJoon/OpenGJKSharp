using System.Numerics;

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

    public static void EnsurePositiveFinite(float value, string paramName, string description)
    {
        if (!IsFinite(value) || value <= 0)
        {
            throw new ArgumentOutOfRangeException(paramName, value, $"{description} must be positive and finite.");
        }
    }
}
