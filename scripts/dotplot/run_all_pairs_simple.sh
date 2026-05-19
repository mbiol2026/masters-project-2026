#!/bin/bash
# run_all_pairs_simple.sh - Automated nucmer pipeline (no logs)

# ===== CONFIGURATION =====
THREADS=20
MIN_IDENTITY=92
MIN_LENGTH=50000
MIN_CLUSTER=100
MIN_MATCH=20

# Define all pairs (reference vs query)
PAIRS=(
    "MH1.fa MH2.fa MH1_vs_MH2"
    "FH1.fa MH1.fa FH1_vs_MH1"
    "FH1.fa MH2.fa FH1_vs_MH2"
    "FH2.fa MH1.fa FH2_vs_MH1"
    "FH2.fa MH2.fa FH2_vs_MH2"
    "UH1.fa FH1.fa UH1_vs_FH1"
    "UH1.fa FH2.fa UH1_vs_FH2"
    "UH1.fa MH1.fa UH1_vs_MH1"
    "UH1.fa MH2.fa UH1_vs_MH2"
)

# Create main output directory
MAIN_DIR="nucmer_all_pairs_results"
mkdir -p "$MAIN_DIR"

# ===== PROCESS EACH PAIR =====
for pair in "${PAIRS[@]}"; do
    # Parse the pair
    REF=$(echo "$pair" | awk '{print $1}')
    QRY=$(echo "$pair" | awk '{print $2}')
    PAIR_NAME=$(echo "$pair" | awk '{print $3}')
    
    echo "========================================="
    echo "Processing: $PAIR_NAME"
    echo "Reference: $REF | Query: $QRY"
    echo "========================================="
    
    # Create pair-specific directory
    PAIR_DIR="$MAIN_DIR/$PAIR_NAME"
    mkdir -p "$PAIR_DIR"
    
    # Check if input files exist
    if [ ! -f "$REF" ]; then
        echo "ERROR: Reference file $REF not found!"
        continue
    fi
    
    if [ ! -f "$QRY" ]; then
        echo "ERROR: Query file $QRY not found!"
        continue
    fi
    
    # Go to pair directory
    cd "$PAIR_DIR" || exit 1
    
    # ----- Step 1: Run nucmer -----
    echo "Step 1/3: Running nucmer..."
    nucmer \
        --mum \
        --mincluster=$MIN_CLUSTER \
        --minmatch=$MIN_MATCH \
        --threads=$THREADS \
        --prefix="${PAIR_NAME}_alignment" \
        "../../$REF" "../../$QRY"
    
    if [ $? -ne 0 ]; then
        echo "ERROR: nucmer failed for $PAIR_NAME"
        cd ../..
        continue
    fi
    
    # ----- Step 2: Filter delta file -----
    echo "Step 2/3: Filtering alignments..."
    delta-filter \
        -i $MIN_IDENTITY \
        -l $MIN_LENGTH \
        -q \
        "${PAIR_NAME}_alignment.delta" > "${PAIR_NAME}_alignment.filtered${MIN_IDENTITY}.delta"
    
    if [ $? -ne 0 ]; then
        echo "ERROR: delta-filter failed for $PAIR_NAME"
        cd ../..
        continue
    fi
    
    # ----- Step 3: Generate PNG plot -----
    echo "Step 3/3: Generating PNG plot..."
    mummerplot \
        --terminal png \
        --size large \
        --title "${PAIR_NAME} Genome Alignment" \
        --R "../../$REF" \
        --Q "../../$QRY" \
        --prefix "${PAIR_NAME}_plot" \
        "${PAIR_NAME}_alignment.filtered${MIN_IDENTITY}.delta"
    
    # Generate coordinates file (optional)
    show-coords \
        -T \
        -r \
        -c \
        -l \
        "${PAIR_NAME}_alignment.filtered${MIN_IDENTITY}.delta" > "${PAIR_NAME}_alignment.filtered${MIN_IDENTITY}.coords" 2>/dev/null
    
    # Count alignments
    ALIGN_COUNT=$(wc -l < "${PAIR_NAME}_alignment.filtered${MIN_IDENTITY}.coords" 2>/dev/null || echo "0")
    
    # Create simple summary
    cat > summary.txt << EOF
=== Summary for $PAIR_NAME ===
Date: $(date)
Reference: $REF
Query: $QRY
Identity: ${MIN_IDENTITY}%
Min length: ${MIN_LENGTH} bp
Filtered alignments: $ALIGN_COUNT
EOF
    
    cd ../..
    echo "Completed: $PAIR_NAME"
    echo ""
done

# Final summary
echo "========================================="
echo "Pipeline complete!"
echo "Results saved in: $MAIN_DIR"
echo ""
echo "Generated plots:"
find "$MAIN_DIR" -name "*.png" -type f | sort
echo ""
echo "To view all plots:"
echo "  eog $MAIN_DIR/*/*.png &"
echo "========================================="
