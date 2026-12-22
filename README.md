# OpenGJKSharp

[![NuGet](https://img.shields.io/nuget/v/OpenGJKSharp)](https://www.nuget.org/packages/OpenGJKSharp)
[![NuGet Downloads](https://img.shields.io/nuget/dt/OpenGJKSharp)](https://www.nuget.org/packages/OpenGJKSharp)
[![Build](https://github.com/HanJaeJoon/OpenGJKSharp/actions/workflows/nuget-publish.yml/badge.svg)](https://github.com/HanJaeJoon/OpenGJKSharp/actions/workflows/nuget-publish.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

OpenGJKSharp is a C# native implementation of the GJK (Gilbert-Johnson-Keerthi) algorithm, designed for efficient collision detection between convex polyhedra in 3D space.
This project is inspired by the original [openGJK](https://github.com/MattiaMontanari/openGJK) (written in C) and reimagined for the .NET ecosystem.

Targets `netstandard2.0`, `netstandard2.1`, `net8.0`, and `net10.0`, so it can be used from .NET Framework 4.6.2+, .NET Core 2.0+, .NET 5+, Unity 2021.2+, and Mono.

What OpenGJKSharp provides:

- Collision tests, minimum distance and closest points (GJK)
- Penetration depth, contact normal and contact points (EPA)
- Ray casts and shape casts for continuous collision detection
- Built-in `Sphere`, `Capsule`, `Box`, `ConvexHull` and `TransformedShape`, plus custom shapes through `ISupportMappable`
- 2D polygons (`Vector2[]`) and double-precision coordinates (`ReadOnlySpan<double>`)
- Allocation-free query loops with a reusable `GjkWorkspace`

## Installation

``` bash
dotnet add package OpenGJKSharp
```

## Usage

Here is an example of detecting a collision between two overlapping cubes:

``` c#
using System.Numerics;
using OpenGJKSharp;

// Cube 1
var a = new Vector3[]
{
    new(0, 0, 0),
    new(1, 0, 0),
    new(0, 1, 0),
    new(1, 1, 0),
    new(0, 0, 1),
    new(1, 0, 1),
    new(0, 1, 1),
    new(1, 1, 1),
};

// Cube 2
var b = new Vector3[]
{
    new(0.5f, 0.5f, 0),
    new(1.5f, 0.5f, 0),
    new(0.5f, 1.5f, 0),
    new(1.5f, 1.5f, 0),
    new(0.5f, 0.5f, 1),
    new(1.5f, 0.5f, 1),
    new(0.5f, 1.5f, 1),
    new(1.5f, 1.5f, 1),
};

bool hasCollision = OpenGjk.HasCollision(a, b);

Console.WriteLine($"Collision detected: {hasCollision}"); // Outputs: True
```

The following image illustrates the collision between the two cubes:

![Collision Example](https://raw.githubusercontent.com/HanJaeJoon/OpenGJKSharp/refs/heads/main/example.png)

## Documentation

| Document | Contents |
|---|---|
| [Usage guide](https://github.com/HanJaeJoon/OpenGJKSharp/blob/main/docs/usage.md) | Penetration depth (EPA), minimum distance, 2D and flat geometry, double precision, `GjkWorkspace`, ray and shape casts, shapes |
| [Migration guide](https://github.com/HanJaeJoon/OpenGJKSharp/blob/main/docs/migration.md) | Breaking changes in 1.0.0, 0.6.0 and 0.3.0, with before/after code |
| [CHANGELOG](https://github.com/HanJaeJoon/OpenGJKSharp/blob/main/CHANGELOG.md) | Changes in each version |

## License

OpenGJKSharp is licensed under [GPL-3.0](LICENSE), following the upstream
[openGJK](https://github.com/MattiaMontanari/openGJK) project. Note that GPL-3.0
has copyleft requirements — if you plan to use this library in closed-source or
commercial software, please review the license terms carefully.
