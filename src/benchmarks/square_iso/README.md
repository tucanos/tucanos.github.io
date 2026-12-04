# Isotropic remeshing in a square

This case remeshes the unit square with an isotropic metric. The square is split along its diagonal into two tagged regions, so the diagonal is an internal tagged interface.

## Configuration

The target size is

$$
h(x,y) = h_{\min} + (h_{\max} - h_{\min})
\left(
1 - \exp\left(
-\frac{(x - 0.5)^2 + (y - 0.25)^2}{0.25^2}
\right)
\right),
$$

with $h_{\min} = 0.001$ and $h_{\max} = 0.3$.

![Initial mesh and tagged regions](mesh.png)

## Remeshing

The initial mesh contains two triangles and is split twice. The metric is then recomputed from the current mesh and the mesh is remeshed five times. The script compares `tucanos` with MMG.

## Results

The quality figure shows the distributions of element quality and normalized edge lengths after the last iteration.

![Element quality and normalized edge-length distributions](quality.png)

The performance figure shows the remeshing time and the final number of elements.

![Remeshing time and final number of elements](perfo.png)

The benchmark script is [`run_test.py`](https://github.com/tucanos/tucanos/blob/main/pytucanos/benchmarks/square_iso/run_test.py).
