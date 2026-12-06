# burkardt-modern

### John Burkardt's Computational Geometry — Modernized to Fortran 2018

John Burkardt's Fortran 90 geometry libraries, cleaned up to compile as standard Fortran 2018 (`gfortran -std=f2018`), with every routine checked against his original.

---

## What Changed

| Before (Burkardt original) | After (`src/modern`) |
|---|---|
| `integer ( kind = 4 )` | `integer` |
| `real ( kind = 8 )` | `double precision` |
| `real ( x, kind = 8 )` | `dble ( x )` |
| A copy of every utility in every file | Only the utilities that file calls |
| `triangle_point_dist_3d` ignored the triangle's interior | Fixed |
| `r8tris2` printed errors, and could stop the program, on bad input | Returns 0 triangles, silently |
| The Bezier surface writers crashed | Fixed |

Routines stay standalone, with no modules, and the Makefile builds them with plain lowercase symbol names.
Not done yet: `intent`, `pure`, `bind(C)`, modules, `do concurrent` and OpenMP.

---

## Libraries

### Core Geometry
| Library | Lines | Description |
|---------|-------|-------------|
| **geometry** | 41,100 | 500+ routines for 2D/3D/ND computational geometry |
| **dutch** | 6,180 | Computational geometry (Dutch school algorithms) |

### Triangulation & Meshing
| Library | Lines | Description |
|---------|-------|-------------|
| **geompack3** | 44,900 | Barry Joe — 2D/3D/ND Delaunay + Voronoi |
| **geompack2** | 14,016 | Extended Delaunay with hole handling |
| **geompack** | 4,042 | Original geompack |
| **triangulation** | 14,586 | 2D triangulation, order 3 and 6 |
| **triangulation_quality** | 2,633 | Mesh quality metrics |
| **polygon_triangulate** | 2,282 | Polygon ear-clipping triangulation |
| **delaunay_lmap_2d** | 3,996 | Delaunay with linear map |
| **table_delaunay** | 3,173 | Delaunay from point sets |

### Sphere Operations
| Library | Lines | Description |
|---------|-------|-------------|
| **stripack** | 8,526 | Robert Renka — spherical Delaunay/Voronoi |
| **sphere_grid** | 3,316 | Multiple sphere grid strategies |
| **sphere_quad** | 3,538 | Quadrature on sphere surfaces |
| **sphere_fibonacci_grid** | 504 | Fibonacci spiral sphere grid |
| **sphere_cubed_grid** | 1,190 | Cube-projected sphere grid |
| **sphere_llt_grid** | 770 | Lat/lon triangle grid |
| **sphere_llq_grid** | 736 | Lat/lon quad grid |
| **sphere_delaunay** | 1,587 | Spherical Delaunay triangulation |
| **sphere_voronoi** | 1,826 | Spherical Voronoi diagram |
| **sphere_stereograph** | 1,452 | Stereographic projection |

### Grid Generation
| Library | Lines | Description |
|---------|-------|-------------|
| **ball_grid** | 554 | Grid points inside 3D ball |
| **cube_grid** | 496 | Grid points inside cube |
| **disk_grid** | 558 | Grid points inside 2D disk |
| **ellipse_grid** | 587 | Grid points inside ellipse |
| **ellipsoid_grid** | 626 | Grid points inside 3D ellipsoid |
| **hex_grid_angle** | 1,430 | Hexagonal grid generation |
| **hypercube_grid** | 549 | Grid inside M-dimensional hypercube |
| **line_grid** | 209 | Grid on 1D line segment |
| **polygon_grid** | 597 | Grid inside polygon |
| **pyramid_grid** | 637 | Grid inside pyramid |
| **simplex_grid** | 1,116 | Grid inside M-dimensional simplex |
| **tetrahedron_grid** | 158 | Grid inside tetrahedron |
| **triangle_grid** | 158 | Grid inside triangle |
| **wedge_grid** | 458 | Grid inside wedge |
| **circle_arc_grid** | 367 | Grid along circular arc |

### Tetrahedral Mesh
| Library | Lines | Description |
|---------|-------|-------------|
| **tet_mesh** | 6,233 | Tet mesh operations |
| **tet_mesh_boundary** | 3,086 | Boundary extraction |
| **tet_mesh_quality** | 3,761 | Quality metrics |
| **tetrahedron_grid** | 569 | Grid inside tetrahedron |
| **tetrahedron_properties** | 2,971 | Circumsphere, insphere, volume, angles |

### Polygon & Polyhedron
| Library | Lines | Description |
|---------|-------|-------------|
| **polygon_properties** | 3,973 | Area, centroid, containment, diameter |
| **polygon_integrals** | 431 | Exact polygon integrals |
| **polygon_grid** | 597 | Grid inside polygon |
| **circle_segment** | 3,020 | Circle segment computations |

### Quadrilateral Mesh
| Library | Lines | Description |
|---------|-------|-------------|
| **quad_mesh** | 5,198 | Quad mesh operations |
| **quad_mesh_rcm** | 4,597 | RCM bandwidth reduction |

### Other
| Library | Lines | Description |
|---------|-------|-------------|
| **felippa** | 6,456 | Quadrature on every geometric primitive |
| **hypersphere_properties** | 1,864 | N-dimensional hypersphere ops |
| **simplex_coordinates** | 557 | Regular simplex vertices in M-D |
| **cvt** | 3,030 | Centroidal Voronoi Tessellation |
| **bezier_surface** | 3,285 | Bezier surface evaluation |
| **tri_surface_io** | 2,192 | Triangle surface I/O |
| **naca** | 541 | NACA airfoil geometry |

---

## Build

```bash
# Build the original and modern trees
make all

# Build one file
make build/modern/core/geometry.o

# Run tests (needs bash and python3)
make test
```

Link the objects you need rather than all 51 at once: many files define the same utilities. Each links
on its own except four, which have the same gap in the originals: `sphere_delaunay` and
`sphere_voronoi` need `stripack`, `geompack` needs `arc_cosine`, and `quad_mesh` needs
`i4vec_sort_heap_a`.

---

## Directory Structure

```
burkardt-modern/
+-- src/
|   +-- original/          Burkardt sources (reference)
|   +-- modern/            Modernized Fortran 2018 sources
|   +-- tests/             Regression tests
+-- scripts/               Modernization tooling
+-- Makefile
+-- README.md
```

---

## Why

The Burkardt collection is the gold standard for computational geometry in Fortran: correct, documented and battle-tested across decades. This repo brings it to standard Fortran 2018 without changing what it computes. `make test` compares every modern routine with its original statement by statement and allows only the fixes listed in `scripts/compare_trees.py`.

**Upstream for:** [forGeo](https://github.com/forKernels/forGeo) (forKernels computational geometry module)

---

## Credits

Original code by **John Burkardt** (University of South Carolina)
https://people.math.sc.edu/Burkardt/f_src/

License: **per routine header.** John Burkardt now distributes his libraries under the MIT license.
Every routine in `src/modern` that matches his current release (by name, or by code for routines he
renamed) says MIT; 45 that could not be matched keep their GNU LGPL line. `src/original` is the
untouched reference copy and keeps the licence it was taken under.

`src/modern/sphere/stripack.f90` is Robert Renka's STRIPACK (ACM TOMS Algorithm 772). Renka's routines
are under the ACM Software License, not Burkardt's; only Burkardt's own additions in it say MIT.
