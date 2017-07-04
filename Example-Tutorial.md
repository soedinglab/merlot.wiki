This example will introduce the MERLoT package using a dataset that represents the embryonic development from the zygote state until the 64 cells state embryo, presented by Guo et al, 2010 (Here is the original [article](http://www.sciencedirect.com/science/article/pii/S1534580710001103))

## Load the MERLoT library:

`library(merlot)`

## Reading the dataset expression matrix and creating manifold coordinates 

Read the example Guo dataset ExpressionMatrix that is distributed with the package:

`DataFile= paste(find.package("merlot"), "/example/GuoDescription.txt", sep="")`
`Dataset=ReadDataset(DataFile)`

The expression matrix is a mxn dimensional matrix where cells are going to be the rows and columns the different expression values for the genes being analyzed.

MERLoT works on manifold coordinates, produced by any dimensionality reduction algorithm. In this example we are going to use the [destiny](https://www.helmholtz-muenchen.de/icb/research/groups/quantitative-single-cell-dynamics/software/destiny/index.html) package in order to calculate a diffusion map from which we are going to use the first 3 coordinates. However other dimensionality reduction algorithms such as Monocle2 or SLICER can also be used to calculate manifold coordinates and use them as input for MERLoT.

`library(destiny)`

`DatasetDM <- DiffusionMap(Dataset$ExpressionMatrix, density.norm = T, verbose = F, sigma="global")`

We keep the first 3 coordinates from the calculated diffusion map.Note that while 3 dimensions are enough for this example, they may not be enough for more complex cases. The more complex a topology is, the more dimensions are usually needed to capture it. Technically, a topology with n bifurcations can be represented in at most n-1 dimensions.

`CellCoordinates=DatasetDM@eigenvectors[,1:3]`

## Scaffold Tree calculation
Given the coordinates from the manifold, MERLoT will first calculate a scaffold tree, whose skeleton will go through different cells in the dataset. This scaffold tree is of fundamental importance to define the tree topology (i.e. location of endpoints, branchpoints and how they are connected) and subsequently initialize the next step where a principal elastic tree will be calculated. 

`ScaffoldTree=CalculateScaffoldTree(CellCoordinates = CellCoordinates)`

The scaffold tree can be visualized using the following function

`plot_scaffold_tree(ScaffoldTree = ScaffoldTree)`

![Scaffold](https://github.com/soedinglab/merlot/blob/master/WikiImages/Scaffold.png)


**Note1:** Automatic visualization of the scaffold tree is only possible for 2 or 3 dimensions.

**Note2:** The scaffold tree function internally uses a python script. In this stage it is critical that the python installation that is used by the active R instance is the one that has all the dependencies installed. If not (e.g. you are using a conda environment), you need to provide the location of the correct python binary to the _python_location_ argument in the _CalculateScaffoldTree()_ function as in the following example:

`ScaffoldTree=CalculateScaffoldTree(CellCoordinates = CellCoordinates, python_location = "/usr/bin/python3")`

## Principal Elastic Tree Calculation 

Having obtained the scaffold tree, it can be used to initialize and calculate a principal elastic tree. Given the tree topology calculated in the previous step, the principal elastic tree will approximate the distribution of cells in the given manifold by minimizing the approximation error between the data and the nodes in the tree and minimizing an energetic function. For more information about principal elastic trees, visit the following [repository](https://github.com/auranic/Elastic-principal-graphs/wiki) from Andrey Zinovyev.

First, the user needs to set the number of nodes that will be use to create the elastic principal tree

`NumberOfNodes=100`

We calculate the elastic principal tree using the scaffold tree for its initialization

`ElasticTree= CalculateElasticTree(ScaffoldTree = ScaffoldTree, N_yk = NumberOfNodes, FixEndpoints = F)`

The method will try to accommodate all N_yk nodes on the tree. Using more nodes increases the resolution of gene expression but it also decreases the number of real cells assigned to each node. Using too many nodes presents two main difficulties: it will either force the tree to assume an unnatural topology in order to accommodate the additional nodes, or it will keep a correct overall topology but assign very few cells to each node. Too many nodes will result in a noisier reconstructed gene expression profile as a function of pseudotime (see next section). On the other hand, using too few nodes will mean that the subtle differences that drive differentiation will be drowned by averaging over very coarse groups. The number of nodes in the elastic tree can be viewed as the resolution of a grid in the (pseudo)temporal coordinate that explains the evolution of the process. 

Additionally to the number of nodes, the principal elastic tree algorithm minimizes an elastic energy function that mainly depends on two parameters: mu and lambda (see this [link](https://github.com/auranic/Elastic-principal-graphs/wiki/Elastic-energy-of-graph-embedding-into-a-multidimensional-space) for a detailed explanation). In order to produce a proper approximation the lambda and mu values need to be in concordance with the number of nodes that are aimed to be included in the tree. For this, we have optimized the lambda and mu values in such a way that the work for the tree topologies that we found in real datasets using 100 nodes for the principal elastic tree. If nonsense topologies result from this step, users can play around modifying the number of nodes to be included in the tree or changing the values for the mu and lambda parameters. By default this values are set to lambda_0 = 2.03e-09, mu_0 = 0.00625. Users can change those values by: 

CalculateElasticTree(ScaffoldTree, N_yk, lambda_0 = new_lambda_0, mu_0 = new_mu_0) 


Plot the principal elastic tree:

`plot_elastic_tree(ElasticTree, colorcells = NULL)`

a vector containing colors for the cells can be given to the function. If no vector is provided an internal palette of colors will be used for the different branches.

![Elastic](https://github.com/soedinglab/merlot/blob/master/WikiImages/Elastic.png)

## Gene Expression Space Embedding

Ideally the lineage of a differentiation process would be studied without dimensionality reduction, in order to preserve the information inherent in gene expression. This is unfeasible because of the noise levels, but the low-dimensional principal tree lets us circumvent this limitation. The low-dimensional tree can be transformed to one in the full gene expression space by mapping nodes as intermediate points of the cells that were assigned to them in manifold space.

The gene expression profiles for the nodes in the elastic tree will be reconstructed by embedding the tree structure in the ExpressionMatrix space.

`EmbeddedTree= GenesSpaceEmbedding(ExpressionMatrix = Dataset$ExpressionMatrix, ElasticTree = ElasticTree)`

## Pseudotime calculation

Pseudotime is an abstract concept quantifying the progress of a cell through differentiation, which instead of being measure in terms of time, it is measure in terms of similarity among the expression profiles respect a starting point. In the context of a tree this progress can be measured as distance from any point - be it an end point(T0=) or a particular cell (C0=). In this way, expert knowledge about the process can be incorporated easily in the calculations.

Calculate pseudotimes for the nodes in the Tree in the low dimensional space or in the full gene expression space

`Pseudotimes=CalculatePseudotimes(ElasticTree, T0 = 1)`

`Pseudotimes=CalculatePseudotimes(EmbeddedTree, T0 = 1)`

T0 tells the function which endpoint in the elastic tree will be considered as the initial time point.
C0 can be used instead of T0 to indicate which cell in the dataset will be considered as the initial time point. 

The pseudotimes for the cells can be visualized using:

`plot_pseudotimes(CellCoordinates, Pseudotimes)`

![Pseudotime](https://github.com/soedinglab/merlot/blob/master/WikiImages/Pseudotime.png)

Plot gene expression profile as a function of pseudotime

`plot_pseudotime_expression_gene(GeneName = "Gata4" , EmbeddedTree = EmbeddedTree, Pseudotimes = Pseudotimes, addlegend = T)`

Plots the averaged expression and the interpolated expression matrices. both matrices are returned as part of a list object

![GeneProfile](https://github.com/soedinglab/merlot/blob/master/WikiImages/GeneProfile.png)


`OrderedMatrix=plot_heatmaps_embedding(Pseudotimes, EmbeddedTree, log_tranform=F)`

## Finding differentially expressed genes between different parts of the tree or in specific branches

Differentially Expressed Genes among two sub populations in the tree

`Group1=EmbeddedTree$Branches[[1]]`

`Group2=EmbeddedTree$Branches[[2]]`

`DifferentiallyExpressedGenes=sub-populations_differential_expression(SubPopulation1 = Group1, SubPopulation2 = Group2, EmbeddedTree = EmbeddedTree, mode = "cells")`

All genes will be sorted according to their p-values (calculated by applying the Kruskall-Wallis method for comparing the two defined sub-populations). The returned object contains the GenesNames, p-values, e-values and original order index in the Gene List (taken from the colnames in the provided ExpressionMatrix). 

Differentially Expressed Genes in a specific branch

`Branch1Genes=branch_differential_expression(Branch =1, EmbeddedTree, mode="cells")`

`Branch2Genes=branch_differential_expression(Branch =2, EmbeddedTree, mode="cells")`

All genes will be sorted according to their p-values (calculated by applying the Kruskall-Wallis method for comparing the selected branch against the rest of the cells in the tree). The returned object contains the GenesNames, p-values, e-values and original order index in the Gene List (taken from the colnames in the provided ExpressionMatrix). 
