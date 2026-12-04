# Anisotropic remeshing in a cube

This case remeshes the unit cube with an anisotropic metric. It is similar to the [linear cube benchmark](https://github.com/UGAWG/adapt-benchmarks/tree/master/cube) from the Unstructured Grid Adaptation Working Group.

## Configuration

The target sizes are

$$
h_x = h_y = 0.1,
\qquad
h_z = h_0 + 2(0.1 - h_0)\,|z - 0.5|,
$$

with $h_0 = 0.001$.

![Initial mesh](mesh.png)

## Remeshing

The initial mesh contains five tetrahedra. The metric is recomputed from the current mesh and the mesh is remeshed five times. The script compares `tucanos`, MMG, `refine`, and avro.

## Results

The quality figure shows the distributions of element quality and normalized edge lengths after the last iteration.

![Element quality and normalized edge-length distributions](quality.png)

The performance figure shows the remeshing time and the final number of elements.

![Remeshing time and final number of elements](perfo.png)

The benchmark script is [`run_test.py`](https://github.com/tucanos/tucanos/blob/main/pytucanos/benchmarks/cube_linear/run_test.py).
