# Usage guide

[README](../README.md) | [Usage guide](usage.md) | [Migration guide](migration.md)

The [README](../README.md) shows the basic collision test. This guide covers every other query.

## Penetration depth and contact normal (EPA)

`ComputeCollisionInformation` runs the GJK algorithm and, when a collision is detected,
the EPA (Expanding Polytope Algorithm) to compute the penetration depth and contact normal:

``` c#
double distance = OpenGjk.ComputeCollisionInformation(a, b, out Vector3 contactNormal);

if (distance <= 0)
{
    // Colliding: -distance is the penetration depth, and contactNormal is a unit vector
    // pointing from the first body toward the second - move b along it (or a against it)
    // by the depth to separate them. Bodies that exactly touch return 0 (it may be
    // negative zero, so test with <= and not with < 0) and a depth of 0.
    Console.WriteLine($"Penetration depth: {-distance}, normal: {contactNormal}");
}
else
{
    // Separated: distance is the minimum distance between the two bodies
    Console.WriteLine($"Distance: {distance}");
}
```

For depenetration, `TryGetPenetration` reports the same result without a sign convention to
get backwards - the depth is always positive and the normal always points from the first body
toward the second:

``` c#
if (OpenGjk.TryGetPenetration(body, ground, out double depth, out Vector3 normal))
{
    position -= normal * (float)depth;   // move the first body out of the second
}
```

Add `pointA`/`pointB` to also get the contact points - the deepest point of each body along
the normal, each on its own body's surface, so that `dot(pointA - pointB, normal) == depth`:

``` c#
if (OpenGjk.TryGetPenetration(a, b, out double depth, out Vector3 normal,
        out Vector3 pointA, out Vector3 pointB))
{
    // pointA is on a's surface, pointB on b's, depth apart along the normal.
    Vector3 contact = (pointA + pointB) / 2;
}
```

Each point lies on its body's support plane along the normal: on a curved surface it is the
body's support point, and on a flat face it is a point of that face, typically a vertex. The
two points need not be aligned across the contact, so a solver that applies one impulse at a
single point per query sees a box resting on a face rock between the face's vertices - resting
contact needs a manifold of several points (for example gathered over frames). When the bodies
are apart (`false`), they are the closest points, the same as `ComputeMinimumDistance`
reports. Every `TryGetPenetration` overload has this variant (`Vector2[]` polygons return
`Vector2` points, `ReadOnlySpan<double>` coordinates write them to 3-element spans).

For exactly concentric bodies every direction is a valid minimum translation, so the
returned normal direction is arbitrary (still unit length).

The depth is exact for polyhedra. Curved shapes (spheres, capsules, and custom support
mappings) cannot be resolved exactly by a finite polytope, so their depth is reported as a
slight overestimate rather than an underestimate, so pushing the bodies apart by it always
separates them. The overestimate is within about 0.3% of the depth for spheres and capsules,
even when one body is fully inside the other. For an overlap shallower than about 1% of the
shape size it is a few 1e-6 of the size instead, which can be a larger share of so small a
depth.

`HasCollision` and `TryGetPenetration` can disagree on a pair that is almost touching.
`HasCollision(a, b)` answers true when the minimum distance is at or below its `precision`,
an absolute distance that defaults to 1e-6 and is not scaled with the bodies, so bodies
5e-7 apart collide for `HasCollision` and are separated for `TryGetPenetration` and
`ComputeCollisionInformation`. Pass `precision: 0` to get the same verdict from all three,
and do so for bodies smaller than about 1e-5, where 1e-6 is a visible part of their size.

## Minimum distance and closest points

`ComputeMinimumDistance` returns the minimum distance between two bodies
(0 when they collide) and can also report the closest point on each body:

``` c#
double distance = OpenGjk.ComputeMinimumDistance(a, b, out Vector3 closestA, out Vector3 closestB);

Console.WriteLine($"Distance: {distance}");
Console.WriteLine($"Closest points: {closestA} <-> {closestB}");
```

The closest points are only meaningful while the bodies are separated, where they lie on
the respective surfaces. Once the bodies overlap there is no closest pair: the distance is
0 and both witness points collapse onto a common point inside the intersection, which is
not on either surface. Use `ComputeCollisionInformation` for that case, or `TryGetPenetration`
with `pointA`/`pointB` for contact points on the surfaces.

## 2D polygons and other flat geometry

Every query also accepts `Vector2[]` polygons, treated as flat shapes on the z = 0 plane, and
reports the depth and normal in that plane:

``` c#
Vector2[] a = [new(0, 0), new(1, 0), new(1, 1), new(0, 1)];
Vector2[] b = [new(0.75f, 0), new(1.75f, 0), new(1.75f, 1), new(0.75f, 1)];

bool hit = OpenGjk.HasCollision(a, b);
double distance = OpenGjk.ComputeMinimumDistance(a, b, out Vector2 onA, out Vector2 onB);
double info = OpenGjk.ComputeCollisionInformation(a, b, out Vector2 contactNormal);

if (OpenGjk.TryGetPenetration(a, b, out double depth, out Vector2 normal))
{
    Console.WriteLine($"{depth} along {normal}");   // 0.25 along <1, 0>
}
```

The same holds for a coplanar pair given in 3D - `Vector3[]` vertices or flat `ConvexHull`
shapes that share a plane - and for two bodies on a common line: the depth is the minimum
translation within the plane (or along the line).

Note that this is a deliberate reading of a degenerate case. In three dimensions the honest
depth of a flat pair is 0, because moving either body out of the shared plane by any amount at
all separates them. Reporting that is useless to a caller working with flat geometry, and
indistinguishable from "not colliding", so the in-plane answer is reported instead. The
consequence is a discontinuity in the thickness of the bodies: a pair 1e-6 thick is genuinely
three-dimensional and gets its out-of-plane depth of 1e-6, while the same pair at thickness 0
gets the in-plane depth.

With `Vector2[]` input the pair is flat by construction. With single-precision `Vector3`
vertices it has to be flat *as quantized*: rotating a coplanar pair by an arbitrary angle moves
each vertex to the nearest `float` and generally leaves the two bodies in slightly different
planes, which is a three-dimensional configuration where the two flat bodies may not intersect
at all. Use the `ReadOnlySpan<double>` overloads, or keep flat geometry on a plane whose
coordinates are exact, when this matters.

## Double-precision input

`Vector3` is single precision, so vertex coordinates are quantized on input - at a
coordinate of 1e6 the spacing of `float` is about 6e-2, and smaller gaps are lost.
Internal math always runs in double precision, and every query also accepts coordinates
as a `ReadOnlySpan<double>` of consecutive (x, y, z) triples when the input itself needs
that range:

``` c#
double[] a = [1e6, 0, 0];
double[] b = [1e6 + 1e-3, 0, 0];

double distance = OpenGjk.ComputeMinimumDistance(a, b);   // 0.001, not 0

Span<double> normal = stackalloc double[3];
double info = OpenGjk.ComputeCollisionInformation(a, b, normal);

if (OpenGjk.TryGetPenetration(a, b, normal, out double depth))
{
    // Same unsigned result as the Vector3 overload: depth is positive, normal points
    // from the first body toward the second.
}
```

These overloads replaced the legacy `CsFunction` (the openGJK C interface, which took a
`[3, n]` array and was removed in 1.0.0); they are the same algorithm with a fuller result
set. See the [migration guide](migration.md#from-07x-to-100).

## Reusing buffers in a query loop (`GjkWorkspace`)

Every query needs working buffers (simplex, support points, EPA polytope). The overloads
shown above allocate them per call, which is fine occasionally but becomes steady garbage
in a physics loop. Pass a `GjkWorkspace` to reuse the buffers instead - after the first few
queries have grown them, further queries of the same kind allocate nothing:

``` c#
var workspace = new GjkWorkspace();

foreach (var (a, b) in pairs)
{
    double distance = OpenGjk.ComputeMinimumDistance(a, b, workspace);
    double info = OpenGjk.ComputeCollisionInformation(a, b, workspace, out Vector3 normal);
}
```

Every `HasCollision`, `ComputeMinimumDistance`, and `ComputeCollisionInformation` overload
has a workspace counterpart, for vertex arrays, 2D polygons, and `ISupportMappable` shapes
alike. A workspace holds no result state, so it can be reused as soon as a query returns.

It is **not thread-safe**: use one workspace per thread (a `[ThreadStatic]` field, or one per
worker). Sharing one between concurrent queries would have them overwrite each other's buffers,
so a query that finds its workspace already occupied throws `InvalidOperationException` instead
of returning a wrong result:

``` c#
var shared = new GjkWorkspace();

Parallel.ForEach(pairs, pair =>
{
    // Throws InvalidOperationException as soon as two queries overlap.
    OpenGjk.ComputeMinimumDistance(pair.A, pair.B, shared);
});

// Correct: one workspace per worker.
var perThread = new ThreadLocal<GjkWorkspace>(() => new GjkWorkspace());

Parallel.ForEach(pairs, pair =>
{
    OpenGjk.ComputeMinimumDistance(pair.A, pair.B, perThread.Value!);
});
```

The same check catches re-entering a query with the workspace it was called from - for example
querying from inside a custom `GetSupportPoint`. A failed query releases its workspace, so the
workspace stays usable after the exception.

## Ray casts and shape casts

`TryCastRay` finds where a ray - the segment from `origin` to `origin + translation` - first
hits an `ISupportMappable` shape, and `TryCastShape` sweeps one shape along a translation and
finds where it first touches another, for continuous collision detection. Both report the hit
as a fraction of the translation in [0, 1]:

``` c#
var box = new Box(new Vector3(5, 0, 0), halfExtents: new Vector3(1, 1, 1));

if (OpenGjk.TryCastRay(box, origin: Vector3.Zero, translation: new Vector3(10, 0, 0),
        out double fraction, out Vector3 normal))
{
    // fraction = 0.4: the ray hits at (4, 0, 0), normal = (-1, 0, 0)
}

var ball = new Sphere(new Vector3(0, 0, 0), radius: 1f);

if (OpenGjk.TryCastShape(ball, box, translation: new Vector3(10, 0, 0),
        out double toi, out Vector3 contactNormal, out Vector3 contactPoint))
{
    // toi = 0.3: moving the ball by 0.3 * translation makes it touch the box,
    // contactNormal = (1, 0, 0) points from the ball toward the box,
    // contactPoint = about (4, 0, 0) - on a curved surface it lags slightly
}
```

The reported fraction never lies past the true time of impact, so moving by it never leaves
the shapes overlapping. Shapes count as touching when they come closer than the touch
distance: about 1e-6 times the size of the larger shape, or a few float ulps of the
coordinates far from the origin, where float support points are coarser than that (one ulp is
about 6e-5 at 1e3). A ray that starts inside the shape or within the touch distance of it,
or a sweep whose shapes overlap or touch at the start, reports a hit with fraction 0 and a
zero normal - use `TryGetPenetration` to separate such a pair.

The two normals point opposite ways, as the sample shows. `TryCastRay` returns the outward
surface normal of the shape at the hit, which faces back toward the ray origin. `TryCastShape`
returns the contact normal from the moving shape toward the static one, the same "first body
toward second" convention as `TryGetPenetration`. Sweeping a tiny sphere instead of casting a
ray therefore gives the negated normal.

The normal is exact on flat faces (except within the touch distance of an edge, where it may
lean toward the adjacent face). On curved surfaces it lags the true normal by about 1e-3 near
the origin (up to 3e-3 on the side of a capsule); far from the origin float resolution
limits it to about 1e-2 for a unit sphere at 1e3. Both queries have `GjkWorkspace` overloads.

To move a shape and slide it along what it hits, sweep, move a skin distance short of the
contact, drop the part of the remaining motion that points into the surface, and repeat. The
skin matters: a cast that starts touching reports fraction 0 with a zero normal, so a loop
that moves exactly to `toi` stalls at the first contact, because every later cast starts
touching. Keep the skin above the touch distance:

``` c#
const float skin = 1e-3f;   // gap kept from contacts
Vector3 remaining = motion;
for (int i = 0; i < 4; i++)
{
    float length = remaining.Length();
    if (length == 0)
    {
        break;
    }

    var mover = new Capsule(position - halfAxis, position + halfAxis, radius);
    if (!OpenGjk.TryCastShape(mover, obstacle, remaining, out double toi, out Vector3 normal, out _))
    {
        position += remaining;   // nothing in the way
        break;
    }

    float moved = Math.Max(0, (float)toi * length - skin);
    position += remaining * (moved / length);
    if (normal == Vector3.Zero)
    {
        break;   // started touching or overlapping: separate with TryGetPenetration
    }

    remaining *= 1 - (moved / length);
    remaining -= Vector3.Dot(remaining, normal) * normal;   // slide along the surface
}
```

With several obstacles, cast against each and use the one with the smallest `toi`.

## Shapes and custom support functions

GJK is a support-function-based algorithm, so shapes like spheres and capsules can be
handled exactly - without tessellation - through the `ISupportMappable` interface.
Built-in shapes live in `OpenGJKSharp.Shapes`:

``` c#
using OpenGJKSharp;
using OpenGJKSharp.Shapes;
using System.Numerics;

var sphere = new Sphere(new Vector3(0, 0, 0), radius: 1f);
var box = new Box(new Vector3(3, 0, 0), halfExtents: new Vector3(1, 1, 1));

bool hit = OpenGjk.HasCollision(sphere, box);
double distance = OpenGjk.ComputeMinimumDistance(sphere, box, out Vector3 onSphere, out Vector3 onBox);
double info = OpenGjk.ComputeCollisionInformation(sphere, box, out Vector3 contactNormal);
```

`Sphere`, `Capsule`, `Box` (oriented, via a `Quaternion`), and `ConvexHull` are provided.

`TransformedShape` places any of them - or your own shape - at a pose, so a shape can be
defined once in local space and moved without rebuilding it. It is the only mutable shape:
`SetPose` updates the pose in place, which keeps a physics loop free of per-frame rebuilds:

``` c#
var hull = new ConvexHull(localPoints);   // built once, in local space
var body = new TransformedShape(hull);
var workspace = new GjkWorkspace();

foreach (var frame in frames)
{
    body.SetPose(frame.Rotation, frame.Position);
    double distance = OpenGjk.ComputeMinimumDistance(body, ground, workspace);
}
```

You can plug in any custom convex shape by implementing the interface:

``` c#
public sealed class Point : ISupportMappable
{
    private readonly Vector3 _position;

    public Point(Vector3 position) => _position = position;

    // Furthest point of the shape in the given direction (world space).
    public Vector3 GetSupportPoint(Vector3 direction) => _position;

    // An interior point, used as the initial guess for GJK.
    public Vector3 GetCenter() => _position;
}
```

### Degenerate shapes

Shapes defined by a thickness parameter require it to be positive: `Sphere` and `Capsule`
reject a zero or negative radius, and `Box` rejects a zero or negative half extent, since
those are almost always a bug rather than an intent. A `Capsule` whose endpoints coincide is
not one of those cases - it is exactly a sphere and is handled as such.

Zero-thickness geometry is supported, through the shapes that take explicit points:
`ConvexHull` accepts a single point, two points (a segment), or coplanar points (a flat
polygon), and a custom `ISupportMappable` may describe any convex set. All of them, including
two coincident points, are queried without special cases.

Their penetration depth follows the rule above - the minimum translation within the plane or
along the line the pair shares - which is worth a moment's thought for a degenerate pair:

- A point inside a segment reports the distance to the *nearer end*, not 0: that is how far it
  has to travel to leave the segment. Same for a point inside a flat polygon, which reports the
  distance to the nearest edge.
- A segment lying exactly on the edge of a flat polygon reports 0. The two do touch, but the
  overlap has no area, so no translation is needed to separate them.
- Two coincident points report 0, which is the same reasoning one dimension lower.

### Custom shapes

Implementations must describe a convex shape, and `GetSupportPoint` must be exact for
the shape - GJK/EPA accuracy depends on it. Note that the public interface uses
single-precision `Vector3`, so support points are float-quantized on input (the
vertex-array API has the same input quantization); internal math runs in double
precision.
