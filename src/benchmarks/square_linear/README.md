# Anisotropic remeshing in a square

This case remeshes the unit square with an anisotropic metric. The square is split along its diagonal into two tagged regions, so the diagonal is an internal tagged interface.

## Configuration

The target sizes are

$$
h_x = 0.1,
\qquad
h_y = h_0 + 2(0.1 - h_0)\,|y - 0.5|,
$$

with $h_0 = 0.001$.

![Initial mesh and tagged regions](mesh.png)

## Remeshing

The initial mesh contains two triangles. The metric is recomputed from the current mesh and the mesh is remeshed five times. The script compares `tucanos` with MMG.

## Results

The quality figure shows the distributions of element quality and normalized edge lengths after the last iteration.

![Element quality and normalized edge-length distributions](quality.png)

The performance figure shows the remeshing time and the final number of elements.

![Remeshing time and final number of elements](perfo.png)

The benchmark script is [`run_test.py`](https://github.com/tucanos/tucanos/blob/main/pytucanos/benchmarks/square_linear/run_test.py).
