# Load required libraries
library(vcfR)
library(ape)
library(phangorn)
library(RColorBrewer)
library(dplyr)

#--------------------
# Constants and Configuration
#--------------------

# patient ID
PATIENT_ID <- "H"

# sample numbering
SAMPLES <- paste0("H", 2:7)  

#--------------------
# Variant Annotation Functions 
#--------------------

# Get unique variants associated with nodes 
get_node_variants <- function(tree, presence_matrix, max_variants_per_node = 3) {
  node_variants <- vector("list", tree$Nnode + length(tree$tip.label))
  names(node_variants) <- c(tree$tip.label, 
                            (length(tree$tip.label) + 1):(tree$Nnode + length(tree$tip.label)))
  
  # find variants unique to each sample
  all_samples <- rownames(presence_matrix)[rownames(presence_matrix) != "HPV_REF"]
  
  for (tip in tree$tip.label) {
    if (tip == "HPV_REF" || !tip %in% rownames(presence_matrix)) next
    
    # Find variants present in this sample
    tip_variants <- colnames(presence_matrix)[presence_matrix[tip, ] == TRUE]
    
    if (length(tip_variants) > 0) {
      # Find other samples (excluding this one)
      other_samples <- setdiff(all_samples, tip)
      
      if(length(other_samples) > 0) {
        # Check which variants are absent from ALL other samples
        other_matrix <- presence_matrix[other_samples, tip_variants, drop = FALSE]
        truly_unique <- tip_variants[colSums(other_matrix) == 0]
        
        if(length(truly_unique) > 0) {
          # Limit number of variants shown per tip
          if(length(truly_unique) > max_variants_per_node) {
            truly_unique <- truly_unique[1:max_variants_per_node]
          }
          node_variants[[tip]] <- truly_unique
        }
      }
    }
  }
  
  return(node_variants)
}

# Helper function to get descendants 
get_descendants <- function(tree, node) {
  children <- tree$edge[tree$edge[,1] == node, 2]
  descendants <- c()
  for(child in children) {
    if(child <= length(tree$tip.label)) {
      descendants <- c(descendants, tree$tip.label[child])
    } else {
      descendants <- c(descendants, get_descendants(tree, child))
    }
  }
  return(descendants)
}

# Format variant labels for display 
format_variant_labels <- function(variants, max_length = 20) {
  if (length(variants) == 0) return(character(0))
  
  # Extract position from variant ID (e.g., "NC_001526.4:57:T:C" -> "57:T>C")
  formatted <- vapply(variants, function(var) {
    parts <- strsplit(var, ":")[[1]]
    if (length(parts) >= 4) {
      pos <- parts[2]
      ref <- parts[3]
      alt <- parts[4]
      short_var <- paste0(pos, ":", ref, ">", alt)
    } else {
      short_var <- var
    }
    
    # Truncate if too long
    if (nchar(short_var) > max_length) {
      short_var <- paste0(substr(short_var, 1, max_length-3), "...")
    }
    
    return(short_var)
  }, character(1))
  
  return(formatted)
}

# Wrap text for plotting labels 
wrap_text <- function(text, width = 20) {
  if (is.null(text) || length(text) == 0) return("")
  variants <- strsplit(text, ", ")[[1]]
  lines <- character(0)
  current_line <- variants[1]
  
  if (length(variants) > 1) {
    for (variant in variants[-1]) {
      if (nchar(current_line) + nchar(variant) + 2 <= width) {
        current_line <- paste(current_line, variant, sep = ", ")
      } else {
        lines <- c(lines, current_line)
        current_line <- variant
      }
    }
  }
  lines <- c(lines, current_line)
  paste(lines, collapse = "\n")
}

# Read and process VCF files into a presence/absence matrix
process_vcf_files <- function(vcf_directory = ".", samples = SAMPLES) {
  cat("\nProcessing VCF files for samples:", paste(samples, collapse = ", "))
  
  all_variants <- list()
  variant_positions <- c()
  
  # Read each VCF file
  for(sample in samples) {
    vcf_file <- file.path(vcf_directory, paste0(sample, ".hpv.vcf.gz"))
    
    if(!file.exists(vcf_file)) {
      warning(paste("VCF file not found:", vcf_file))
      next
    }
    
    cat(sprintf("\nReading %s...", vcf_file))
    
    # Read VCF file
    vcf <- read.vcfR(vcf_file, verbose = FALSE)
    
    if(nrow(vcf) == 0) {
      cat(sprintf(" - No variants found in %s", sample))
      all_variants[[sample]] <- data.frame()
      next
    }
    
    # Extract variant information
    fix_data <- getFIX(vcf)
    
    # Extract genotype information
    gt_data <- extract.gt(vcf, element = "GT")
    
    # Create variant dataframe
    variants <- data.frame(
      CHROM = fix_data[, "CHROM"],
      POS = as.numeric(fix_data[, "POS"]),
      REF = fix_data[, "REF"],
      ALT = fix_data[, "ALT"],
      GENOTYPE = if(ncol(gt_data) > 0) gt_data[, 1] else rep("./.", nrow(fix_data)),
      SAMPLE = sample,
      stringsAsFactors = FALSE
    )
    
    # Filter for variants that are actually called as alternate (0/1 or 1/1)
    # Keep only variants where genotype indicates presence of alternate allele
    variants$IS_VARIANT <- grepl("1", variants$GENOTYPE) & !grepl("\\./\\.", variants$GENOTYPE)
    variants <- variants[variants$IS_VARIANT, ]
    
    # Create unique variant ID
    if(nrow(variants) > 0) {
      variants$VARIANT_ID <- paste(variants$CHROM, variants$POS, variants$REF, variants$ALT, sep = ":")
      all_variants[[sample]] <- variants
      variant_positions <- c(variant_positions, variants$VARIANT_ID)
    } else {
      all_variants[[sample]] <- data.frame()
    }
    
    cat(sprintf(" - %d variants with alternate genotypes", nrow(variants)))
  }
  
  # Get unique variant positions across all samples
  unique_variants <- unique(variant_positions)
  cat(sprintf("\nTotal unique variants across all samples: %d", length(unique_variants)))
  
  if(length(unique_variants) == 0) {
    stop("No variants found across all samples! Check your VCF files.")
  }
  
  # Create presence/absence matrix
  presence_matrix <- matrix(FALSE, 
                            nrow = length(samples), 
                            ncol = length(unique_variants),
                            dimnames = list(samples, unique_variants))
  
  # Fill the matrix based on genotype calls
  for(sample in samples) {
    if(sample %in% names(all_variants) && nrow(all_variants[[sample]]) > 0) {
      sample_variants <- all_variants[[sample]]$VARIANT_ID
      presence_matrix[sample, sample_variants] <- TRUE
    }
  }
  
  # Add HPV_REF as root (no variants present)
  hpv_ref_row <- matrix(FALSE, nrow = 1, ncol = ncol(presence_matrix))
  rownames(hpv_ref_row) <- "HPV_REF"
  colnames(hpv_ref_row) <- colnames(presence_matrix)
  presence_matrix <- rbind(hpv_ref_row, presence_matrix)
  
  cat("\nPresence/absence matrix created:")
  cat(sprintf("\n- Samples: %d (including HPV_REF root)", nrow(presence_matrix)))
  cat(sprintf("\n- Variants: %d", ncol(presence_matrix)))
  cat(sprintf("\n- Total presence events: %d", sum(presence_matrix)))
  
  # Show variant distribution per sample
  cat("\nVariants per sample:")
  for(sample in samples) {
    if(sample %in% rownames(presence_matrix)) {
      count <- sum(presence_matrix[sample, ])
      cat(sprintf("\n%s: %d variants", sample, count))
    }
  }
  
  return(list(
    presence_matrix = presence_matrix,
    variant_details = all_variants,
    unique_variants = unique_variants
  ))
}

# Create a distance matrix for additional analysis
create_distance_matrix <- function(presence_matrix) {
  # Jaccard distance
  jaccard_dist <- function(x, y) {
    intersection <- sum(x & y)
    union <- sum(x | y)
    if(union == 0) return(0)
    return(1 - (intersection / union))
  }
  
  n_samples <- nrow(presence_matrix)
  dist_matrix <- matrix(0, nrow = n_samples, ncol = n_samples)
  rownames(dist_matrix) <- colnames(dist_matrix) <- rownames(presence_matrix)
  
  for(i in 1:n_samples) {
    for(j in 1:n_samples) {
      if(i != j) {
        dist_matrix[i, j] <- jaccard_dist(presence_matrix[i, ], presence_matrix[j, ])
      }
    }
  }
  
  return(dist_matrix)
}

# Calculate Robinson-Foulds distance between trees
safe_rf_distance <- function(tree1, tree2) {
  tryCatch({
    # Ensure both trees have the same tip labels
    if(!setequal(tree1$tip.label, tree2$tip.label)) {
      return(NA)
    }
    
    # Use RF.dist from ape package
    rf_dist <- RF.dist(tree1, tree2)
    return(rf_dist)
  }, error = function(e) {
    return(NA)
  })
}

#--------------------
# Main Tree Building Function
#--------------------

build_hpv_phylo_tree <- function(vcf_directory = ".", samples = SAMPLES, 
                                 num_bootstrap = 100, output_pdf = TRUE, 
                                 show_variants = TRUE, max_variants_per_node = 3,
                                 build_distance_trees = TRUE) {
  
  cat("\n=== Building HPV Phylogenetic Tree ===")
  cat(sprintf("\nPatient: %s", PATIENT_ID))
  cat(sprintf("\nSamples: %s", paste(samples, collapse = ", ")))
  
  # Process VCF files
  vcf_results <- process_vcf_files(vcf_directory, samples)
  presence_matrix <- vcf_results$presence_matrix
  
  # Check if we have enough variants for tree building
  if(ncol(presence_matrix) < 2) {
    stop("Insufficient variants for tree building. Need at least 2 variants.")
  }
  
  # Remove variants that are present in all samples or no samples (uninformative)
  variant_sums <- colSums(presence_matrix)
  informative_variants <- variant_sums > 0 & variant_sums < nrow(presence_matrix)
  
  if(sum(informative_variants) < 2) {
    warning("Very few informative variants. Tree may not be reliable.")
  }
  
  presence_matrix <- presence_matrix[, informative_variants, drop = FALSE]
  
  cat(sprintf("\nUsing %d informative variants for tree building", ncol(presence_matrix)))
  
  # Convert to phyDat object for parsimony analysis
  binary_matrix_char <- apply(presence_matrix, 2, function(x) ifelse(x, "1", "0"))
  data_phy <- phyDat(binary_matrix_char, type = "USER", levels = c("0", "1"))
  
  # Build maximum parsimony tree and find all equally good trees
  cat("\nSearching for most parsimonious trees...")
  
  # Find one good tree first
  mp_tree <- pratchet(data_phy, trace = 0)
  mp_tree <- acctran(mp_tree, data_phy)
  
  # Get the parsimony score
  parsimony_score <- parsimony(mp_tree, data_phy)
  cat(sprintf("\nOptimal parsimony score: %d", parsimony_score))
  
  # Find all trees with the same parsimony score
  cat("\nSearching for all equally parsimonious trees...")
  
  all_mp_trees <- list()
  max_attempts <- 100
  
  for(attempt in 1:max_attempts) {
    # Generate random starting tree
    random_tree <- rtree(length(data_phy), tip.label = names(data_phy))
    
    # Optimize it
    opt_tree <- optim.parsimony(random_tree, data_phy, trace = 0)
    opt_tree <- acctran(opt_tree, data_phy)
    
    # Check if it has the optimal score
    tree_score <- parsimony(opt_tree, data_phy)
    
    if(tree_score == parsimony_score) {
      # Check if this topology is already in our list
      is_duplicate <- FALSE
      for(existing_tree in all_mp_trees) {
        if(all.equal.phylo(opt_tree, existing_tree, use.edge.length = FALSE)) {
          is_duplicate <- TRUE
          break
        }
      }
      
      if(!is_duplicate) {
        all_mp_trees <- append(all_mp_trees, list(opt_tree))
        cat(sprintf("\nFound unique tree %d with score %d", length(all_mp_trees), tree_score))
      }
    }
    
    # Stop if we have found enough trees or after many attempts
    if(length(all_mp_trees) >= 10 || attempt == max_attempts) {
      break
    }
  }
  
  # Convert to multiPhylo
  class(all_mp_trees) <- "multiPhylo"
  
  cat(sprintf("\nFound %d equally parsimonious trees with score %d", 
              length(all_mp_trees), parsimony_score))
  
  # Create consensus tree only if we have multiple trees
  if(length(all_mp_trees) > 1) {
    cat("\nCreating consensus tree...")
    consensus_tree <- consensus(all_mp_trees, p = 0.5)  # 50% majority rule consensus
    
    # Get consensus support values
    consensus_support_prop <- prop.clades(consensus_tree, all_mp_trees)
    consensus_support <- consensus_support_prop * 100
    
    # Ensure consensus values are reasonable (0-100%)
    consensus_support[consensus_support > 100] <- 100
    consensus_support[consensus_support < 0] <- 0
    
    # Root the consensus tree using HPV_REF as outgroup
    if("HPV_REF" %in% consensus_tree$tip.label) {
      consensus_tree <- root(consensus_tree, outgroup = "HPV_REF", resolve.root = TRUE)
      cat("\nConsensus tree rooted using HPV_REF as outgroup")
    }
    
    # Set equal branch lengths for readability
    consensus_tree$edge.length <- rep(1, nrow(consensus_tree$edge))
    
    # Use consensus tree for further analysis
    mp_tree <- consensus_tree
  } else {
    cat("\nOnly one optimal tree found - using single tree")
    consensus_support <- rep(100, mp_tree$Nnode)  # All nodes have 100% support
    
    # Root the single tree
    if("HPV_REF" %in% mp_tree$tip.label) {
      mp_tree <- root(mp_tree, outgroup = "HPV_REF", resolve.root = TRUE)
    }
    
    # Set equal branch lengths
    mp_tree$edge.length <- rep(1, nrow(mp_tree$edge))
  }
  
  # Perform bootstrap analysis for statistical confidence
  cat(sprintf("\nPerforming bootstrap analysis (%d replicates)...", num_bootstrap))
  
  # Build bootstrap trees
  bs_trees <- bootstrap.phyDat(data_phy, FUN = pratchet, bs = num_bootstrap)
  
  # Make sure all trees are rooted the same way for comparison
  bs_trees_rooted <- lapply(bs_trees, function(tree) {
    if("HPV_REF" %in% tree$tip.label) {
      root(tree, outgroup = "HPV_REF", resolve.root = TRUE)
    } else {
      tree
    }
  })
  
  # Convert to multiPhylo if needed
  if(class(bs_trees_rooted) != "multiPhylo") {
    class(bs_trees_rooted) <- "multiPhylo"
  }
  
  # Calculate bootstrap support
  bootstrap_support <- prop.clades(mp_tree, bs_trees_rooted) * 100
  
  # Ensure bootstrap values are reasonable (0-100%)
  bootstrap_support[bootstrap_support > 100] <- 100
  bootstrap_support[bootstrap_support < 0] <- 0
  
  cat(sprintf("\nBootstrap support range: %.1f%% to %.1f%%", 
              min(bootstrap_support, na.rm = TRUE), 
              max(bootstrap_support, na.rm = TRUE)))
  
  # Build distance-based trees if requested
  distance_trees <- list()
  if(build_distance_trees) {
    cat("\n\n=== Building Distance-Based Trees ===")
    
    # Calculate Jaccard distance matrix
    cat("\nCalculating Jaccard distance matrix...")
    dist_matrix <- create_distance_matrix(presence_matrix)
    dist_obj <- as.dist(dist_matrix)
    
    cat(sprintf("\nDistance matrix created: %d x %d", nrow(dist_matrix), ncol(dist_matrix)))
    
    # Neighbor-Joining
    cat("\nBuilding Neighbor-Joining tree...")
    tryCatch({
      nj_tree <- nj(dist_obj)
      if("HPV_REF" %in% nj_tree$tip.label) {
        nj_tree <- root(nj_tree, outgroup = "HPV_REF", resolve.root = TRUE)
      }
      nj_tree$edge.length <- rep(1, nrow(nj_tree$edge))
      distance_trees$nj <- nj_tree
      cat(" - completed successfully")
    }, error = function(e) {
      cat(sprintf(" - ERROR: %s", e$message))
    })
    
    # UPGMA
    cat("\nBuilding UPGMA tree...")
    tryCatch({
      upgma_tree <- upgma(dist_obj)
      if("HPV_REF" %in% upgma_tree$tip.label) {
        upgma_tree <- root(upgma_tree, outgroup = "HPV_REF", resolve.root = TRUE)
      }
      upgma_tree$edge.length <- rep(1, nrow(upgma_tree$edge))
      distance_trees$upgma <- upgma_tree
      cat(" - completed successfully")
    }, error = function(e) {
      cat(sprintf(" - ERROR: %s", e$message))
    })
    
    # FastME
    cat("\nBuilding FastME tree...")
    tryCatch({
      fastme_tree <- fastme.bal(dist_obj)
      if("HPV_REF" %in% fastme_tree$tip.label) {
        fastme_tree <- root(fastme_tree, outgroup = "HPV_REF", resolve.root = TRUE)
      }
      fastme_tree$edge.length <- rep(1, nrow(fastme_tree$edge))
      distance_trees$fastme <- fastme_tree
      cat(" - completed successfully")
    }, error = function(e) {
      cat(sprintf(" - ERROR: %s", e$message))
    })
    
    cat(sprintf("\nSuccessfully built %d distance-based trees", length(distance_trees)))
  }
  
  # Create visualizations
  if(output_pdf) {
    # Main consensus tree
    filename <- paste0("hpv_consensus_tree_patient_", PATIENT_ID, ".pdf")
    pdf(filename, width = 10, height = 8)
    
    plot(mp_tree,
         type = "phylogram",
         direction = "rightwards",
         show.tip.label = TRUE,
         cex = 1.0,
         font = 2,
         label.offset = 0.2,
         main = paste("HPV Consensus Phylogenetic Tree - Patient", PATIENT_ID),
         sub = paste("Consensus of", length(all_mp_trees), "equally parsimonious trees"))
    
    # Add support values
    nTips <- length(mp_tree$tip.label)
    for(i in 1:mp_tree$Nnode) {
      nodeNum <- nTips + i
      consensus_val <- consensus_support[i]
      bootstrap_val <- bootstrap_support[i]
      
      # Show consensus support (green) and bootstrap support (blue)
      if(!is.na(consensus_val) && consensus_val >= 50) {
        nodelabels(paste0(round(consensus_val, 0), "%"),
                   node = nodeNum,
                   adj = c(1.2, -0.8),
                   frame = "none",
                   cex = 0.7,
                   col = "darkgreen")
      }
      
      if(!is.na(bootstrap_val) && bootstrap_val >= 50) {
        nodelabels(paste0(round(bootstrap_val, 0), "%"),
                   node = nodeNum,
                   adj = c(1.2, 0.2),
                   frame = "none",
                   cex = 0.7,
                   col = "blue")
      }
    }
    
    # Add variant annotations (if requested)
    if(show_variants) {
      cat("\nAdding unique variant annotations to tips...")
      node_variants <- get_node_variants(mp_tree, presence_matrix, max_variants_per_node)
      
      for (tip in mp_tree$tip.label) {
        if (tip %in% names(node_variants) && length(node_variants[[tip]]) > 0) {
          tip_index <- which(mp_tree$tip.label == tip)
          tip_coords <- list(
            x = node.depth.edgelength(mp_tree)[tip_index],
            y = node.height(mp_tree)[tip_index]
          )
          
          formatted_variants <- format_variant_labels(node_variants[[tip]])
          variant_text <- wrap_text(paste(formatted_variants, collapse = ", "))
          
          text(tip_coords$x, tip_coords$y + 0.4,
               variant_text,
               cex = 0.8,
               col = "purple",
               adj = c(0.5, 0),
               font = 2)
        }
      }
    }
    
    # Color tips
    tip_colors <- ifelse(mp_tree$tip.label == "HPV_REF", "black", rainbow(length(samples)))
    tiplabels(pch = 19, col = tip_colors, cex = 1.5)
    
    # Add legend
    legend_items <- c("HPV Reference", "Sample", "Consensus Support ≥50%", "Bootstrap Support ≥50%")
    legend_pch <- c(19, 19, NA, NA)
    legend_col <- c("black", "red", "darkgreen", "blue")
    legend_text_col <- c("black", "black", "darkgreen", "blue")
    
    if(show_variants) {
      legend_items <- c(legend_items, "Unique Variants")
      legend_pch <- c(legend_pch, NA)
      legend_col <- c(legend_col, "purple")
      legend_text_col <- c(legend_text_col, "purple")
    }
    
    legend("bottomleft",
           legend = legend_items,
           pch = legend_pch,
           col = legend_col,
           text.col = legend_text_col,
           bty = "n",
           cex = 0.8)
    
    add.scale.bar(cex = 0.8, font = 2)
    dev.off()
    cat(sprintf("\nConsensus tree saved to: %s", filename))
    
    # Individual trees PDF
    if(length(all_mp_trees) > 1) {
      individual_filename <- paste0("hpv_all_trees_patient_", PATIENT_ID, ".pdf")
      pdf(individual_filename, width = 12, height = 8)
      
      n_trees <- length(all_mp_trees)
      par(mfrow = c(ceiling(n_trees/2), 2), mar = c(2, 1, 2, 1))
      
      for(i in 1:n_trees) {
        tree_i <- all_mp_trees[[i]]
        
        if("HPV_REF" %in% tree_i$tip.label) {
          tree_i <- root(tree_i, outgroup = "HPV_REF", resolve.root = TRUE)
        }
        tree_i$edge.length <- rep(1, nrow(tree_i$edge))
        
        plot(tree_i,
             type = "phylogram",
             direction = "rightwards",
             show.tip.label = TRUE,
             cex = 0.8,
             font = 2,
             label.offset = 0.1,
             main = paste("Tree", i, "of", n_trees))
        
        if(show_variants) {
          node_variants_i <- get_node_variants(tree_i, presence_matrix, max_variants_per_node = 2)
          
          for (tip in tree_i$tip.label) {
            if (tip %in% names(node_variants_i) && length(node_variants_i[[tip]]) > 0) {
              tip_index <- which(tree_i$tip.label == tip)
              tip_coords <- list(
                x = node.depth.edgelength(tree_i)[tip_index],
                y = node.height(tree_i)[tip_index]
              )
              
              formatted_variants <- format_variant_labels(node_variants_i[[tip]], max_length = 15)
              variant_text <- wrap_text(paste(formatted_variants, collapse = ", "), width = 15)
              
              text(tip_coords$x, tip_coords$y + 0.3,
                   variant_text,
                   cex = 0.6,
                   col = "purple",
                   adj = c(0.5, 0),
                   font = 2)
            }
          }
        }
        
        tip_colors <- ifelse(tree_i$tip.label == "HPV_REF", "black", rainbow(length(samples)))
        tiplabels(pch = 19, col = tip_colors, cex = 1.0)
      }
      
      dev.off()
      cat(sprintf("\nIndividual trees saved to: %s", individual_filename))
    }
    
    # Distance trees PDF
    if(length(distance_trees) > 0) {
      distance_filename <- paste0("hpv_distance_trees_patient_", PATIENT_ID, ".pdf")
      pdf(distance_filename, width = 12, height = 8)
      
      n_methods <- length(distance_trees)
      par(mfrow = c(ceiling(n_methods/2), 2), mar = c(2, 1, 3, 1))
      
      for(method in names(distance_trees)) {
        tree <- distance_trees[[method]]
        
        plot(tree,
             type = "phylogram",
             direction = "rightwards",
             show.tip.label = TRUE,
             cex = 1.0,
             font = 2,
             label.offset = 0.1,
             main = paste(toupper(method), "Tree - Patient", PATIENT_ID))
        
        # Add variant annotations to distance trees (if requested)
        if(show_variants) {
          cat(sprintf("\nAdding variant annotations to %s tree...", toupper(method)))
          node_variants_dist <- get_node_variants(tree, presence_matrix, max_variants_per_node = 2)
          
          for (tip in tree$tip.label) {
            if (tip %in% names(node_variants_dist) && length(node_variants_dist[[tip]]) > 0) {
              tip_index <- which(tree$tip.label == tip)
              tip_coords <- list(
                x = node.depth.edgelength(tree)[tip_index],
                y = node.height(tree)[tip_index]
              )
              
              formatted_variants <- format_variant_labels(node_variants_dist[[tip]], max_length = 15)
              variant_text <- wrap_text(paste(formatted_variants, collapse = ", "), width = 15)
              
              text(tip_coords$x, tip_coords$y + 0.3,
                   variant_text,
                   cex = 0.7,
                   col = "purple",
                   adj = c(0.5, 0),
                   font = 2)
            }
          }
        }
        
        tip_colors <- ifelse(tree$tip.label == "HPV_REF", "black", rainbow(length(samples)))
        tiplabels(pch = 19, col = tip_colors, cex = 1.2)
        
        # Add legend for distance trees (if showing variants)
        if(show_variants) {
          legend("bottomright",
                 legend = c("HPV Reference", "Sample", "Unique Variants"),
                 pch = c(19, 19, NA),
                 col = c("black", "red", "purple"),
                 text.col = c("black", "black", "purple"),
                 bty = "n",
                 cex = 0.6)
        }
        
        add.scale.bar(cex = 0.8)
      }
      
      dev.off()
      cat(sprintf("\nDistance trees saved to: %s", distance_filename))
    }
    
    # Combined comparison PDF
    if(length(distance_trees) > 0) {
      combined_filename <- paste0("hpv_all_methods_patient_", PATIENT_ID, ".pdf")
      pdf(combined_filename, width = 16, height = 12)
      
      all_trees <- c(list(parsimony_consensus = mp_tree), distance_trees)
      n_methods <- length(all_trees)
      par(mfrow = c(2, ceiling(n_methods/2)), mar = c(2, 1, 3, 1))
      
      for(method in names(all_trees)) {
        tree <- all_trees[[method]]
        
        plot(tree,
             type = "phylogram",
             direction = "rightwards",
             show.tip.label = TRUE,
             cex = 1.0,
             font = 2,
             label.offset = 0.1,
             main = paste(toupper(gsub("_", " ", method)), "- Patient", PATIENT_ID))
        
        # Add variant annotations to all trees in combined PDF (if requested)
        if(show_variants) {
          node_variants_combined <- get_node_variants(tree, presence_matrix, max_variants_per_node = 2)
          
          for (tip in tree$tip.label) {
            if (tip %in% names(node_variants_combined) && length(node_variants_combined[[tip]]) > 0) {
              tip_index <- which(tree$tip.label == tip)
              tip_coords <- list(
                x = node.depth.edgelength(tree)[tip_index],
                y = node.height(tree)[tip_index]
              )
              
              formatted_variants <- format_variant_labels(node_variants_combined[[tip]], max_length = 12)
              variant_text <- wrap_text(paste(formatted_variants, collapse = ", "), width = 12)
              
              text(tip_coords$x, tip_coords$y + 0.3,
                   variant_text,
                   cex = 0.6,
                   col = "purple",
                   adj = c(0.5, 0),
                   font = 2)
            }
          }
        }
        
        tip_colors <- ifelse(tree$tip.label == "HPV_REF", "black", rainbow(length(samples)))
        tiplabels(pch = 19, col = tip_colors, cex = 1.2)
        
        if(method == "parsimony_consensus") {
          nTips <- length(tree$tip.label)
          for(i in 1:tree$Nnode) {
            nodeNum <- nTips + i
            support_val <- consensus_support[i]
            if(!is.na(support_val) && support_val >= 50) {
              nodelabels(paste0(round(support_val, 0), "%"),
                         node = nodeNum,
                         adj = c(1.2, -0.5),
                         frame = "none",
                         cex = 0.6,
                         col = "darkgreen")
            }
          }
          
          # Add comprehensive legend for parsimony tree
          if(show_variants) {
            legend("bottomright",
                   legend = c("HPV Reference", "Sample", "Consensus Support", "Unique Variants"),
                   pch = c(19, 19, NA, NA),
                   col = c("black", "red", "darkgreen", "purple"),
                   text.col = c("black", "black", "darkgreen", "purple"),
                   bty = "n",
                   cex = 0.5)
          }
        } else {
          # Add legend for distance trees
          if(show_variants) {
            legend("bottomright",
                   legend = c("HPV Reference", "Sample", "Unique Variants"),
                   pch = c(19, 19, NA),
                   col = c("black", "red", "purple"),
                   text.col = c("black", "black", "purple"),
                   bty = "n",
                   cex = 0.5)
          }
        }
        
        add.scale.bar(cex = 0.8)
      }
      
      dev.off()
      cat(sprintf("\nCombined methods saved to: %s", combined_filename))
    }
  }
  
  # Print summary statistics
  cat("\n\n=== Summary Statistics ===")
  cat(sprintf("\nTotal variants processed: %d", length(vcf_results$unique_variants)))
  cat(sprintf("\nInformative variants used: %d", ncol(presence_matrix)))
  cat(sprintf("\nParsimony score: %d", parsimony_score))
  cat(sprintf("\nNumber of equally parsimonious trees: %d", length(all_mp_trees)))
  cat(sprintf("\nConsensus support (mean): %.1f%%", mean(consensus_support, na.rm = TRUE)))
  cat(sprintf("\nBootstrap support (mean): %.1f%%", mean(bootstrap_support, na.rm = TRUE)))
  
  # Tree topology comparisons
  if(length(distance_trees) > 0) {
    cat("\n\n=== Tree Method Comparison ===")
    cat("\nRobinson-Foulds distances from parsimony consensus:")
    for(method in names(distance_trees)) {
      rf_dist <- safe_rf_distance(mp_tree, distance_trees[[method]])
      if(!is.na(rf_dist)) {
        cat(sprintf("\n%s: %.1f", toupper(method), rf_dist))
      } else {
        cat(sprintf("\n%s: Cannot calculate", toupper(method)))
      }
    }
  }
  
  # Print pairwise Jaccard distances
  cat("\n\n=== Pairwise Jaccard Distances ===")
  dist_matrix <- create_distance_matrix(presence_matrix)
  samples_only <- rownames(presence_matrix)[rownames(presence_matrix) != "HPV_REF"]
  
  for(i in 1:(length(samples_only)-1)) {
    for(j in (i+1):length(samples_only)) {
      cat(sprintf("\n%s vs %s: %.3f", samples_only[i], samples_only[j], 
                  dist_matrix[samples_only[i], samples_only[j]]))
    }
  }
  
  cat("\n\nDistances from HPV_REF:")
  for(sample in samples_only) {
    cat(sprintf("\nHPV_REF vs %s: %.3f", sample, dist_matrix["HPV_REF", sample]))
  }
  
  return(list(
    tree = mp_tree,
    presence_matrix = presence_matrix,
    consensus_support = consensus_support,
    bootstrap_support = bootstrap_support,
    all_mp_trees = all_mp_trees,
    parsimony_score = parsimony_score,
    variant_details = vcf_results$variant_details,
    num_equally_parsimonious = length(all_mp_trees),
    distance_trees = distance_trees
  ))
}

#--------------------
# Main Execution
#--------------------

# Run the analysis
cat("Starting HPV phylogenetic analysis...\n")

# Check if VCF files exist
missing_files <- c()
for(sample in SAMPLES) {
  vcf_file <- paste0(sample, ".hpv.vcf.gz")
  if(!file.exists(vcf_file)) {
    missing_files <- c(missing_files, vcf_file)
  }
}

if(length(missing_files) > 0) {
  cat("WARNING: Missing VCF files:\n")
  for(file in missing_files) {
    cat(sprintf("- %s\n", file))
  }
  cat("Please ensure all VCF files are in the current directory.\n")
} else {
  cat("All VCF files found. Proceeding with analysis...\n")
}

# Run the main analysis
results <- build_hpv_phylo_tree(vcf_directory = "C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH", 
                                samples = SAMPLES,
                                num_bootstrap = 100,
                                output_pdf = TRUE,
                                show_variants = FALSE,
                                max_variants_per_node = 3,
                                build_distance_trees = TRUE)

cat("\n=== Analysis Complete ===")
cat(sprintf("\nResults saved for Patient %s", PATIENT_ID))
cat(sprintf("\nFinal tree has %d tips and %d internal nodes", 
            length(results$tree$tip.label), results$tree$Nnode))
cat(sprintf("\nParsimony score: %d", results$parsimony_score))
cat(sprintf("\nVariants used: %d", ncol(results$presence_matrix)))

# Print final tree structure
cat("\n\nFinal tree tip labels:")
for(i in 1:length(results$tree$tip.label)) {
  cat(sprintf("\n%d: %s", i, results$tree$tip.label[i]))
}

cat("\n\nAnalysis complete! Check the generated PDF files for results.\n")