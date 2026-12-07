## Project-wide settings, sourced by 05, 06 and 07.

# simulated_data
#   TRUE  : the Dstl BHI/CHL MaxQuant input is synthetic. Some significance
#           thresholds are loosened (06: nominal p < 0.2 instead of padj < 0.1)
#           and 05 selects arbitrary proteins for the Figure 5 validation plot,
#           so every downstream step has something to work on.
#   FALSE : real data, the thresholds used in the paper.
# Change this one line to switch.
simulated_data <- FALSE
