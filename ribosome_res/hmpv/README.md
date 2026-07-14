# HMPV Module Notes

## References and Clades

HMPV has two major clades, A and B. Clade A divides into A1 and A2; A2 branches
into A2a and A2b, and A2b into A2b1 and A2b2 (also called A2c). The more
prevalent A2b2 includes G-gene duplications of 111–180 nt, most commonly 111 nt.

```mermaid
---
config:
  layout: layered
  flowchart:
    curve: linear
  layered:
    edgeRouting: straight
---
flowchart TD
  HMPV --> A & B
  A --> A1 & A2
  B --> B1 & B2
  A2 --> A2a & A2b
  A2b --> A2b1
  A2b ---> A2b2["A2b2 (111-180nt G-gene duplication, more prevalent)"]
```

The HMPV module uses one reference per major clade. To guide selection, we
generated separate multiple-sequence alignments for A and B and used their
consensus sequences for BLASTn searches.

### HMPV-A: OL794418.1

The alignment included 533 sequences spanning A, A1, A2a, A2b1, and A2b2. The
top BLASTn hit, PV796920.1, was 98.7% similar to the consensus and 99.32%
similar to NCBI's Viral Annotation DefineR's (VADR) A2b2 reference, OL794418.1.
We selected VADR's reference since it is a published sequence and also to
promote consistency between DAIS-ribosome and VADR outputs. Testing the module
detected expected indels in A1, A2a, and A2b1 sequences relative to this
reference.

### HMPV-B: OL794438.1

The alignment included 184 B1 and B2 sequences. The top BLASTn hit was the B1
sequence OL794372.1, with 99.30% sequence similarity with the consensus. We
selected OL794438.1 to represent the expected B2-predominant query population.
It is a complete, ambiguity-free B2 genome with nine internally consistent CDS
annotations and 99.03% similarity to VADR's B2 reference, OL794387.1. Matched
screening showed comparable B2 CDS coverage, with a slightly longer G gene: 732
versus 729 nt for OL794438.1.

## Protein Products

There are eight genes with nine protein products in HMPV:

| Segment Name | Products                  | Amino acid length                | Genbank Protein Accession (HMPV_B-OL794438.1) | Genbank Protein Accession (HMPV_A-OL794418.1) |
| ------------ | ------------------------- | -------------------------------- | --------------------------------------------- | --------------------------------------------- |
| N            | Nucleoprotein             | 394 aa                           | WAB08231.1                                    | WAB08051.1                                    |
| P            | Phosphoprotein            | 294 aa                           | WAB08232.1                                    | WAB08052.1                                    |
| M            | Matrix protein            | 259 aa                           | WAB08233.1                                    | WAB08053.1                                    | 
| F            | Fusion protein            | 539 aa                           | WAB08234.1                                    | WAB08054.1                                    |
| M2-1         | Matrix protein-1          | 187 aa                           | WAB08235.1                                    | WAB08055.1                                    |
| M2-2         | Matrix protein-2          | 71 aa                            | WAB08236.1                                    | WAB08056.1                                    |
| SH           | Short hydrophobic protein | 177 aa (HMPV_B), 183 aa (HMPV_A) | WAB08237.1                                    | WAB08057.1                                    |
| G            | Attachment glycoprotein   | 243 aa (HMPV_B), 261 aa (HMPV_A) | WAB08238.1                                    | WAB08058.1                                    |
| L            | Large polymerase protein  | 2005 aa                          | WAB08239.1                                    | WAB08059.1                                    |
