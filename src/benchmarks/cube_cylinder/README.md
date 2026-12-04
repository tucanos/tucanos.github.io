# Anisotropic remeshing of a cube-cylinder

This case is the [polar-1](https://github.com/UGAWG/adapt-benchmarks/tree/master/cube-cylinder) benchmark from the Unstructured Grid Adaptation Working Group. It remeshes a cube with a cylindrical hole using an anisotropic metric.

## Configuration

Let $r = \sqrt{x^2 + y^2}$. The target sizes in the cylindrical frame are

$$
h_r = h_0 + 2(0.1 - h_0)\,|r - 0.5|,
\qquad
h_t = 0.1,
\qquad
h_z = 0.1,
$$

with $h_0 = 0.001$. The metric is rotated from the cylindrical frame to the Cartesian frame at every vertex.

> [!NOTE]
> The metric is not limited at each remeshing step in this benchmark.

![Initial mesh](mesh.png)

## Initial mesh

The Gmsh `.geo` files generate an initial volume mesh and a surface mesh for the cylindrical boundary:

```bash
wget https://raw.githubusercontent.com/UGAWG/adapt-benchmarks/master/cube-cylinder/cube-cylinder.step
wget https://raw.githubusercontent.com/UGAWG/adapt-benchmarks/master/cube-cylinder/cube-cylinder.egads
wget https://raw.githubusercontent.com/UGAWG/adapt-benchmarks/master/cube-cylinder/cube-cylinder.meshb
gmsh cube-cylinder.geo -3 -o cube-cylinder.mesh
gmsh cube-cylinder-boundary.geo -2 -o cube-cylinder-boundary.mesh
```

## Remeshing

The initial mesh is remeshed five times, recomputing the metric from the current mesh at every iteration. The script compares `tucanos`, MMG, and `refine`.

## Results

The quality figure shows the distributions of element quality and normalized edge lengths after the last iteration. Edge lengths below $2$ are shown.

![Element quality and normalized edge-length distributions](quality.png)

The performance figure shows the remeshing time and the final number of elements.

![Remeshing time and final number of elements](perfo.png)

The benchmark script is [`run_test.py`](https://github.com/tucanos/tucanos/blob/main/pytucanos/benchmarks/cube_cylinder/run_test.py).
