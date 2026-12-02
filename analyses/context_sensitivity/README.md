# Sensitivity to model context and input length

The two workflows reproduce the predictor panels for the supplementary
context performance figure using the same GFP_optimized evaluation set.

| Predictor | Configurations (nt) | What varies |
| --- | --- | --- |
| [AlphaGenome](alphagenome/README.md) | 16,384, 131,072, 524,288, 1,048,576 | Length of the N-padded prediction input |
| [OpenSpliceAI](openspliceai/README.md) | 80, 400, 2,000, 10,000 | MANE checkpoint and its model-defined context |

Each workflow documents its archived inputs, metric calculation and panel
generation. The AlphaGenome workflow also reproduces its construct-level
bootstrap for context selection.
