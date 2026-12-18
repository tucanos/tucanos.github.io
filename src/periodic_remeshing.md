# Periodic remeshing

`tucanos` can remesh a mesh while preserving a periodic correspondence between two boundary tags. The supported case is one periodic pair whose boundaries do not intersect.

Implementation reference: `tucanos/src/remesher/periodic.rs`.

## Periodicity definition

A `Periodicity<D>` describes how vertices on the source boundary `from` are mapped to the target boundary `to`:

$$
T(x) = R (x - c) + c + t,
$$

where $R$ is a rotation, $c$ is a rotation center, and $t$ is a translation. Pure translations use $R = I$ and $c = 0$. The 2D rotation constructor takes `(from, to, center, angle)`; the 3D rotation constructor takes `(from, to, center, axis, angle)`.

Before remeshing, `Periodicity::compute` validates the boundary correspondence on the current mesh:

- no vertex belongs to both periodic boundaries;
- both boundaries contain the same number of vertices;
- for each target vertex $x_{to}$, the nearest transformed source vertex $T(x_{from})$ is within tolerance;
- every source boundary face maps to an existing target boundary face.

The returned map contains pairs $(i_{from}, i_{to})$.

## Remeshing algorithm

`PeriodicRemesher::new(periodicity, n_layers, tol)` remeshes with a band of `n_layers` elements around each periodic boundary. The periodic boundaries themselves are not modified by the first pass; the interface between periodic bands and the core is remeshed in a dedicated periodic pass.

The algorithm has four stages.

### 1. Remesh the core while freezing periodic boundaries

The periodic boundary face tags are temporarily negated so the standard remesher treats them as fixed. A normal sequential remeshing pass is then run on the whole mesh. After this pass, the periodic boundary tags are restored on both the original and remeshed meshes.

This step improves the interior while keeping the two periodic boundaries identical to their input discretizations.

### 2. Extract periodic bands

Elements are tagged by their distance, in element layers, from the periodic boundaries:

- `1`: within `n_layers` of `from`;
- `2`: within `n_layers` of `to`;
- `3`: core.

The classification starts from vertices incident to `from` or `to` faces, then grows by adjacency. An error is raised when an element is within `n_layers` of both periodic sides, or when the two periodic boundaries intersect at a vertex.

The mesh is then split into three submeshes (`core`, `from` band, `to` band). Metrics attached to vertices are transferred to the corresponding submesh vertices.

### 3. Remesh one stitched periodic interface

The `from` band is mapped onto the `to` side:

- its vertices are transformed by $T$;
- its non-`from` boundary face tags are offset to avoid collisions and recorded in a tag map;
- its vertex metrics are rotated by $R$.

The transformed `from` band is merged into the `to` band, excluding the duplicated periodic face tag. The result is one interface mesh that contains the periodic seam as an internal boundary.

This interface mesh is remeshed with a `PeriodicGeometry`. For geometric queries on mapped tags, `PeriodicGeometry` applies the inverse transform, queries the underlying geometry on the original tag, then maps the projected point (and normal direction) back:

$$
p = T\!\left(\Pi_{tag_{orig}}\!\left(T^{-1}(p_{query})\right)\right).
$$

In 3D, edge tags are also remapped because edge tags depend on parent face tags. Edges coming from the transformed band are evaluated through the periodic transform; edges from the untransformed band only need a tag alias.

### 4. Reassemble the mesh

The remeshed interface is merged back into the core:

1. add elements of the remeshed interface tagged as the `to` side;
2. apply $T^{-1}$ to the remeshed interface, rename its `to` boundary to `from`;
3. add elements of that transformed interface tagged as the `from` side.

The original element tag is restored, mapped face tags are translated back, temporary negative faces are removed, and face orientation is fixed after the merge.

The final mesh has remeshed interior and interface regions, while the two periodic boundaries remain related by $T$.

## Assumptions and limitations

- only one periodic pair is handled by `PeriodicRemesher`;
- the mesh must have a single element tag;
- `n_layers` must be at least 1;
- the periodic boundaries must not share vertices;
- the initial `from`/`to` boundaries must already match under $T$ within `tol`.

For a rotation periodicity, this excludes the case where both periodic boundaries extend to the rotation axis (rotation center in 2D): points on the axis are fixed by $T$, so an axis vertex on the `from` boundary is also on the `to` boundary and is currently rejected by `Periodicity::compute`.

`Periodicity::compute` and `PeriodicRemesher` return errors when these assumptions are violated (for example shared periodic vertices, mismatched vertex counts, missing mapped faces, or `n_layers == 0`).

## Rust example

This example remeshes a unit square with a horizontal translation periodicity between tags `2` and `4` (the left and right boundaries of `rectangle_mesh`).

```rust
# extern crate tmesh;
# extern crate tucanos;
use tmesh::{
    assert_delta,
    mesh::{Mesh, Mesh2d, rectangle_mesh},
};
