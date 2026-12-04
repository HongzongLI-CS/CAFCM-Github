# Collaborative annealing fuzzy c-means (CAFCM)

This MATLAB implementation converts fuzzy memberships into hard cluster assignments by gradually decreasing the fuzziness exponent. Several fuzzy c-means modules explore alternative partitions to reduce sensitivity to initialization.

## Cite CAFCM

Hongzong Li and Jun Wang (2024). “From Soft Clustering to Hard Clustering: A Collaborative Annealing Fuzzy c-Means Algorithm.” *IEEE Transactions on Fuzzy Systems*, **32**(3), 1181–1194. [DOI 10.1109/TFUZZ.2023.3319663](https://doi.org/10.1109/TFUZZ.2023.3319663).

```bibtex
@article{TFUZZ-Li-Wang2024,
  author  = {Li, Hongzong and Wang, Jun},
  title   = {From Soft Clustering to Hard Clustering: A Collaborative Annealing Fuzzy c-Means Algorithm},
  journal = {IEEE Transactions on Fuzzy Systems},
  year    = {2024},
  volume  = {32},
  number  = {3},
  pages   = {1181--1194},
  doi     = {10.1109/TFUZZ.2023.3319663}
}
```

[CityUHK abstract](https://scholars.cityu.edu.hk/en/publications/from-soft-clustering-to-hard-clustering-a-collaborative-annealing/)

### Quick Start

The demo uses MATLAB with the Statistics and Machine Learning Toolbox.

From the repository directory, run `run('demo.m')` in MATLAB. The default example clusters the red wine quality data using the polynomial schedule (`schedule=2`), and appends the objective, runtime and labels to `example_1_cafcm.txt`.

```matlab
[resulting_label,obj_value,time_cost]=cafcm(X,n,m,p,schedule,M,N);
[resulting_label,obj_value,time_cost]=cafcm(X,n,m,p,schedule);
[resulting_label,obj_value,time_cost]=cafcm(X,n,m,p);
```

where $X$ is a dataset, $n$ is the number of samples, $m$ is the number of features, $p$ is the number of clusters, $schedule=1$ uses the exponential cooling schedule, $schedule=2$ uses the polynomial cooling schedule, $M$ is the termination criteria, and $N$ is the population size.



### Contact

Welcome to contact me via e-mail if you have any questions (hongzong.li.cn@gmail.com or hongzli2-c@my.cityu.edu.hk)
