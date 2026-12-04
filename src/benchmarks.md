# Benchmarks

Two benchmark suites track different parts of `tucanos`:

- **Continuous microbenchmarks** measure core mesh operations and gradient/Hessian kernels. They run on every push to `main` and on pull requests.
- **Remeshing benchmarks** run complete adaptation loops on canonical 2D and 3D cases and compare the resulting meshes and runtimes with other remeshers.

## Continuous microbenchmarks

The [Continuous Benchmark workflow](https://github.com/tucanos/tucanos/blob/main/.github/workflows/benchmark.yml) runs

```text
cargo bench -p tmesh --bench mesh -- --output-format bencher
```

with `RAYON_NUM_THREADS=2`, then publishes the results with [`github-action-benchmark`](https://github.com/benchmark-action/github-action-benchmark). The dashboard is updated from `main`; pull-request runs are reported in the workflow summary.

- [Interactive benchmark dashboard](https://tucanos.github.io/tucanos/dev/bench/)
- [Raw benchmark data](https://tucanos.github.io/tucanos/dev/bench/data.js)

<iframe src="https://tucanos.github.io/tucanos/dev/bench/" title="tucanos continuous benchmark dashboard" style="width:100%;height:800px;border:1px solid #ddd;"></iframe>

The current suite covers:

| Group | Benchmarks |
| --- | --- |
| `mesh_ops_64` | `all_faces`, `edges`, `fix` |
| `derivatives_64` | `gradient_l2proj`, `gradient_ls_linear`, `gradient_ls_quadratic`, `hessian_l2proj`, `hessian_ls_quadratic` |

Each point in the dashboard is a commit. Runtime measurements are indicative: the benchmarks run on shared CI runners, so use the trend rather than individual absolute values.

## Remeshing benchmarks

The remeshing cases live in [`pytucanos/benchmarks`](https://github.com/tucanos/tucanos/tree/main/pytucanos/benchmarks). Each case provides an initial mesh, a target metric, and a `run_test.py` script that generates three figures:

- `mesh.png`: the initial mesh and tagged regions;
- `quality.png`: element-quality and edge-length distributions after remeshing;
- `perfo.png`: remeshing time and final element count.

| Case | Metric | Domain | Comparisons |
| --- | --- | --- | --- |
| [Square, anisotropic](benchmarks/square_linear/) | anisotropic | unit square | tucanos, MMG |
| [Square, isotropic](benchmarks/square_iso/) | isotropic | unit square | tucanos, MMG |
| [Cube, anisotropic](benchmarks/cube_linear/) | anisotropic | unit cube | tucanos, MMG, refine, avro |
| [Cube, isotropic](benchmarks/cube_iso/) | isotropic | unit cube | tucanos, MMG, refine, avro, Omega_h |
| [Cube-cylinder, anisotropic](benchmarks/cube_cylinder/) | anisotropic | cube with cylindrical hole | tucanos, MMG, refine |

### Updating the figures

The microbenchmark dashboard is updated automatically by CI. The remeshing figures are produced by the benchmark scripts and copied into this repository. From the documentation repository root:

```bash
for case in square_iso square_linear cube_iso cube_linear cube_cylinder; do
    cp "../tucanos/pytucanos/benchmarks/$case/"*.png "src/benchmarks/$case/"
done
```

Run the cases with `pytucanos/benchmarks/run_all.sh` in the source repository before copying the figures. The script uses the container image defined by `pytucanos/benchmarks/Dockerfile`; see the [Dockerfile](https://github.com/tucanos/tucanos/blob/main/pytucanos/benchmarks/Dockerfile) for the pinned remesher versions.
