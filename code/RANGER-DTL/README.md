Code for RANGER-DTL 2.0 Analyses.

NOTE: The following Python scripts are written for Microsoft Powershell. UNIX-based users may need to adapt the code to run on MacOS. 

Directory contents: 
- **run_ranger_Tsweep.py**: runs Ranger-DTL on input file for T=5 to T=12
- **extract_transfer_events.py**: collects all transfer event lines for all reconciliation files for a specified transfer cost
- **count_transfer_support.py**: aggregates transfer support by distinct transfer (ordered by recipient) from the extra_transfer_events.py output
- 261112_kpiccodonnt_redo.nwk: _cdtB_ nucleotide tree
- 261112_cdtbaa_smartgapredo2.nwk: CdtB amino acid tree
- : ML species topology
- : Alternative species topology
