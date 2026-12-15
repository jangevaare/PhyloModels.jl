module PhyloModels

  using PhyloTrees,
        SubstitutionModels,
        GeneticBitArrays

  import SubstitutionModels._π
  import Random
  import Random: rand, AbstractRNG
  using StatsBase: sample, Weights
  using LinearAlgebra: mul!

  # Re-export all of PhyloTrees, SubstitutionModels, and GeneticBitArrays
  for name in names(PhyloTrees)
    @eval export $(name)
  end

  for name in names(SubstitutionModels)
    @eval export $(name)
  end

  for name in names(GeneticBitArrays)
    @eval export $(name)
  end

  const NodeDNA = Dict{Int64, DNASeq}
  const NodeRNA = Dict{Int64, RNASeq}

  # PhyloTrees.postorder also accepts forests. These operations require one
  # rooted tree and must validate it before consuming any random numbers.
  function _rooted_postorder(tree::Tree)
    isempty(tree.nodes) && throw(ArgumentError("Tree must contain a root"))
    count(node -> isempty(node.in), values(tree.nodes)) == 1 ||
      throw(ArgumentError("Tree must have exactly one root"))
    all(length(node.in) <= 1 for node in values(tree.nodes)) ||
      throw(ArgumentError("Nodes must have at most one parent"))
    return postorder(tree)
  end

  include("loglikelihood.jl")
  include("simulate.jl")

  export NodeDNA, NodeRNA, simulate!, simulate, rand, loglikelihood, LikelihoodWorkspace, loglikelihood!

end # module
