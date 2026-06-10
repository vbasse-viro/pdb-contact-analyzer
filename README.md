\# Viral PDB Contact Analyzer



\## Overview

A Python-based structural biology tool designed to parse high-resolution `.pdb` files (specifically viral nucleoproteins and capsids) and map atomic-level contacts. 



This script extracts both intramolecular and intermolecular (cross-subunit) contacts for specific target residues, enabling rapid identification of critical salt bridges, hydrogen bonds, and steric interactions within viral replication machinery.



\## Tech Stack

\* Python 3

\* `Biopython` for 3D coordinate parsing and NeighborSearch spatial indexing



\## Biological Application

In the context of virology (e.g., Respiratory Syncytial Virus (RSV) nucleoprotein oligomerization), this tool automates the discovery of inter-chain interactions. The output distances (in Ångströms) can be routed directly into network graph visualizers (like D3.js) to map the structural vulnerabilities or stabilization points of viral complexes.



\## Usage Example

```bash

python contact\_analyzer.py rsv\_N\_rings.pdb A 27

