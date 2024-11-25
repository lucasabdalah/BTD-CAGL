# Alternating Group Lasso for Block-Term Tensor Decomposition

<div style="text-align: justify"> 

We introduce a MATLAB toolbox implementing an alternating optimization algorithm for a well-posed, penalized formulation of the approximate Block Term Decomposition (BTD) problem. The algorithm, known as Alternating Group Lasso (AGL), jointly estimates both the model structure and its parameters [<a href="#reference-1">1</a>].

## Context

### Compute BTD via AGL
The BTD is a tensor decomposition technique particularly useful to analyze and represent multiway data structures, where the data can be rearranged as multidimensional arrays. It aims to decompose a higher-order tensor into a sum of simpler block tensors. Each block term represents a component tensor that captures specific patterns or structures (i.e, underlying characteristics in original data) within the original tensor. The BTD may be regarded as a generalization of matrix-based factorization, such as the Singular Value Decomposition, to tensors.

The AGL algorithm perform BTD by imposing structured sparsity on the decomposition factors. It operates by alternately optimizing the factors while applying group lasso constraints, which encourages block-wise sparsity in the tensor's components. This approach allows BTD to effectively decompose multi-dimensional data into a sum of low-rank block terms, capturing the underlying patterns and structure more efficiently. AGL's ability to enforce constraints improves decomposition accuracy, making it valuable in fields such as signal processing and machine learning.

### AGL in Sources Separation Context
The blind source separation (BSS) model appears as an approach to address the cocktail party problem, aiming to separate mixed signals into their individual source components. It relies on techniques to identify the independent sources based on their mathematical properties. BSS algorithms analyze the mixed signals received by multiple sensors to estimate the original source signals.

A recording composed of $K$ channels and $N$ time samples can naturally be stored in a matrix $\mathbf{Y} \in \mathbb{R}^{K \times N}$. This matrix may be expressed as the factorization:

$$
  \mathbf{Y} = \mathbf{M} \mathbf{S}^\mathsf{T} = \sum_{r = 1}^R \mathbf{m}_{\cdot r} \mathbf{s}_{\cdot r}^\mathsf{T} \, ,
$$

where the columns of the factor matrix $\mathbf{S} \in \mathbb{R}^{N \times R}$, denoted by  $\mathbf{s}_{\cdot r}$, represent the temporal patterns or source signals contributing to the observed recording through the corresponding spatial patterns $\mathbf{m}_{\cdot r}$, which are the columns of the mixing matrix $\mathbf{M} \in \mathbb{R}^{K \times R}$. The mixing matrix models the propagation of the original sources to the sensors, where $1 \leq r \leq R$, and $R$ represents the number of source signals.

The only prior information available is the mixture $\mathbf{Y}$. Since the factor matrices are unknown in real applications, matrix-based techniques such as Principal Component Analysis (PCA) and Independent Component Analysis (ICA) are commonly employed to estimate $\hat{\mathbf{M}}^{-1}$, the inverse of the mixing matrix [<a href="#reference-2">2</a>]. However, these matrix-based methods impose strong constraints (e.g., orthogonality between spatial factors and statistical independence) that may not have a solid foundation in practical applications, thereby limiting their flexibility in capturing the true underlying structure of complex data.

### Application: Constrained Alternating Group Lasso
The Constrained Alternating Group Lasso **(CAGL)** is a constrained AGL approach designed to perform BTD in the Hankel domain. When the sources can be represented as sums of exponentials, we build our model by mapping the an observed recording $\mathbf{Y}$ into a structured tensor $\mathcal{Y}$ via row-Hankelization:

![map_a_signal_into_a_Hankel_matrix](results\map_a_signal_into_a_Hankel_matrix.gif)

This mapping is performed for each channel in $\mathbf{Y}$. The resulting data tensor is constructed by stacking each Hankel matrix along the third dimension of the tensor. Then, CAGL will simultaneously estimate the parameters $R$ and $L_r$, which represent the number of blocks and the rank of each block, respectively.

$$
  {\mathcal{Y}} = \sum_{r = 1}^{R}\mathbf{H}_{r} \circ \mathbf{c}_r
$$

![Tensor_Hankel_BTD](results\Tensor_Hankel_BTD.png)

## Usage

### Demo 1
[`demo1_structure.m`](demo1_structure.m) builds a Hankel-BTD model with random matrices and estimates its factors using the CAGL algorithm.

### Demo 2
[`demo2_structure.m`](demo2_structure.m) builds a Hankel-BTD model and estimates its factors using the CAGL algorithm. It is based on [`demo1_structure.m`](demo1_structure.m), but modified to perform the estimation Monte Carlo Method (as specified by the RMC variable). The script plots the relative frequency of the true L_s rank estimation of each block. ![demo2_structure](results\demo2_structure.png)

### Demo 3
[`demo3_synthetic.m`](demo3_synthetic.m) apply CAGL in a data-driven scenario, we construct a Hankel-BTD model using a synthetic ECG signal. The CAGL algorithm estimates the model factors, effectively performing BSS and recovering the original sources. For this simple case, we apply a $\gamma$-sweeping procedure along 10 values of $\gamma$. Further details can be found in [<a href="#reference-1">1</a>].

We downsample our data by a factor of 10, then we perform the Hankel mapping to build our tensor $\mathcal{Y}$, as in the following figure:
![Tensor_Hankel_map](results\Tensor_Hankel_map.png)

This script uses the file: [`ecg_synthetic.mat`](ecg_synthetic.mat)
The script plots:
- Synthetic ECG data downsampled
- Original sources vs estimated sources

![demo3_data](results\demo3_data.png)
![demo3_synthetic](results\demo3_synthetic.png)

### Demo 4
[`demo4_synthetic.m`](demo4_synthetic.m) repeats the previous experiment but does so in a generalized manner. If more than two blocks are present, the results will be displayed in subplots.

The script performs the following tasks:
- Maps the Hankel matrices into signal vectors to plot all estimated sources.

![demo4_synthetic](results\demo4_synthetic.png)

### Functions
The functions and auxiliar data are in the folder `Utils`:

- [`caglbtd.m`](utils/caglbtd.m) 
- [`cadzowh.m`](utils/cadzowh.m) 
- [`completestruct.m`](utils/completestruct.m) 
- [`ensureOddColumns.m`](utils/ensureOddColumns.m) 
- [`extsources.m`](utils/extsources.m) 
- [`filter_FIR_downsample10.m`](utils/filter_FIR_downsample10.mat) 
- [`Hankelize.m`](utils/Hankelize.m) 
- [`kr.m`](utils/kr.m) 
- [`lshankel.m`](utils/lshankel.m) 
- [`munfold.m`](utils/munfold.m) 
- [`plotBlocks.m`](utils/plotBlocks.m) 
- [`projhankel.m`](utils/projhankel.m) 
- [`s0531_rem_clean_proc.m`](utils/s0531_rem_clean_proc.mat) 
- [`stridh.m`](utils/stridh.m) 
- [`syntheticECG_stridh.m`](utils/syntheticECG_stridh.m) 
- [`Tensorization_Hankel.m`](utils/Tensorization_Hankel.m)


## Cite
<a id="reference-1"></a> [1] J. H. de M. Goulart, P. M. R. de Oliveira, R. C. Farias, V. Zarzoso, and P. Comon, “Alternating Group Lasso for Block-Term Tensor Decomposition and Application to ECG Source Separation,” IEEE Transactions on Signal Processing, vol. 68, pp. 2682–2696, 2020, doi: [10.1109/TSP.2020.2985591](https://doi.org/10.1109/TSP.2020.2985591).

### Further References
<a id="reference-2"></a> [2] P. M. R. de Oliveira and V. Zarzoso, “Block Term Decomposition of ECG Recordings for Atrial Fibrillation Analysis: Temporal and Inter-Patient Variability,” Journal of Communication and Information Systems, vol. 34, no. 1, Art. no. 1, Apr. 2019, doi: [10.14209/jcis.2019.12](https://doi.org/10.14209/jcis.2019.12).
<a id="reference-3"></a> [3] L. Abdalah, P. M. R. De Oliveira, W. Freitas, and V. Zarzoso,“Tensor-Based Noninvasive Atrial Fibrillation Complexity Index For Catheter Ablation,” in 2020 Computing in Cardiology, Sep. 2020, pp. 1–4. doi: [10.22489/CinC.2020.379](https://doi.org/10.22489/CinC.2020.379).


## Contributors
### Documentation and demo scripts

| **Lucas Abdalah** $^{1, 2}$ | ([lucas.abdalah@gtel.ufc.br](mailto:lucas.abdalah@gtel.ufc.br)) | 
|:--------|:--------|


### Research Paper Authors
| Henrique Goulart $^{3}$         | ([henrique.goulart@irit.fr](mailto:henrique.goulart@irit.fr))                               |
|:--------------------------------|:--------------------------------------------------------------------------------------------|
| Pedro M R de Oliveira $^{4}$    | ([pedro.marinho@bioserenity.com](mailto:pedro.marinho@bioserenity.com))                     |
| Rodrigo Cabral $^{1}$           | ([rodrigo.cabral-farias@univ-cotedazur.fr](mailto:Rodrigo.CABRAL-FARIAS@univ-cotedazur.fr)) |
| Vicente Zarzoso $^{1}$          | ([vicente.zarzoso@univ-cotedazur.fr](mailto:vicente.zarzoso@univ-cotedazur.fr))             |
| Pierre Comon $^{5}$             | -                                                                                           |

$^1$ Université Côte d'Azur, CNRS, I3S Laboratory, Sophia Antipolis, France.
$^2$ Federal University of Ceará, Fortaleza, Brazil.
$^3$ Toulouse INP, IRIT, Toulouse, France.
$^4$ BioSerenity, Paris, France.
$^5$ CNRS, Grenoble, France.

## Requirements
- [MATLAB](https://matlab.mathworks.com/)
  - This code was last reviewed and tested in MATLAB version R2021a.
  - Previously, it was tested in R2017b.
- [Tensorlab](https://tensorlab.net/)
  - From Tensorlab, we use the function [`Kathri-Rao`](utils/kr.m) product.


## Version Update
24/09/20: Version 1 release: CAPES-COFECUB Project

## License

[LICENSE-CC-BY-NC-ND](LICENSE-CC-BY-NC-ND.txt)

</div>