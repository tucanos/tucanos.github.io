# Isotropic remeshing in a cube

This case remeshes the unit cube with an isotropic metric.

## Configuration

The target size is

$$
h(x,y,z) = h_{\min} + (h_{\max} - h_{\min})
\left(
1 - \exp\left(
-\frac{(x - 0.5)^2 + (y - 0.25)^2 + (z - 0.25)^2}{0.5^2}
\right)
\right),
$$

with $h_{\min} = 0.01$ and $h_{\max} = 0.3$.

![Initial mesh](mesh.png)

## Remeshing

The initial mesh contains five tetrahedra and is split three times. The metric is then recomputed from the current mesh and the mesh is remeshed three times. The script compares `tucanos`, MMG, `refine`, avro, and Omega_h.

## Results

The quality figure shows the distributions of element quality and normalized edge lengths after the last iteration.

![Element quality and normalized edge-length distributions](quality.png)

The performance figure shows the remeshing time and the final number of elements.

![Remeshing time and final number of elements](perfo.png)

The benchmark script is [`run_test.py`](https://github.com/tucanos/tucanos/blob/main/pytucanos/benchmarks/cube_iso/run_test.py).
