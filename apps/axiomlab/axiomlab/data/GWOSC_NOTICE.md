# Public strain data attribution

The `gw_strain_check` example in `examples.json` and `examples/gw_strain_check.json` contains public LIGO Hanford strain from GWOSC's GW150914-v3 / GWTC-1 release. Data copyright and attribution remain with their original providers, including the LIGO Scientific Collaboration and Virgo Collaboration. GWOSC is a service of the LIGO Scientific Collaboration, Virgo Collaboration and KAGRA.

- Dataset: https://doi.org/10.7935/82H3-HH23
- Metadata: https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/
- File: https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5
- License: Creative Commons Attribution 4.0 International, https://creativecommons.org/licenses/by/4.0/
- Acknowledgements: https://gwosc.org/acknowledgement/
- Reference: R. Abbott et al., SoftwareX 13 (2021), 100658, https://doi.org/10.1016/j.softx.2021.100658

Changes: selected samples 62720 through 63231, retained the intersected per-second quality masks, and serialized values/metadata to JSON. No filtering, resampling or amplitude scaling was applied. The extracted data retain CC BY 4.0 terms; the MIT code license does not replace that license. No endorsement of AxiomLab is implied.
