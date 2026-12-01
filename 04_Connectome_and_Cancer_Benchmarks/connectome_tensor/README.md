# Biological Connectome Tensor (Drosophila melanogaster)
**Whole-Brain Neuronal Wiring Diagram in PyTorch Sparse CSR Format**

---

## 1. Primary Dataset Provenance & Official Source
* **Organism:** *Drosophila melanogaster* (Adult female fruit fly).
* **Dataset:** FlyWire Whole-Brain Connectome (FAFB v783).
* **Official Primary Repository:** Princeton University & Cambridge University FlyWire Consortium.
* **Direct Access & Download Portal:** [https://codex.flywire.ai](https://codex.flywire.ai) | [https://flywire.ai](https://flywire.ai)
* **Peer-Reviewed Publications:**
  1. Dorkenwald, S., et al. "Neuronal wiring diagram of an adult brain." *Nature* 634, 124–138 (2024). DOI: [10.1038/s41586-024-07558-y](https://doi.org/10.1038/s41586-024-07558-y)
  2. Schlegel, P., et al. "Whole-brain annotation and multi-connectome marker atlas for Drosophila." *Nature* 634, 139–152 (2024). DOI: [10.1038/s41586-024-07686-5](https://doi.org/10.1038/s41586-024-07686-5)

---

## 2. Tensor Mathematical Specifications
* **File:** `graph_core.pt`
* **Format:** PyTorch Serialized Dictionary (`torch.load`, map_location='cpu').
* **Dimensions:**
  - $N = 23,214$ verified reconstructed biological neurons (Nodes).
  - $E = 2,552,344$ directed chemical synapses (Edges).
* **Storage Representation:** Compressed Sparse Row (CSR) format:
  - `crow`: Tensor of shape `[23215]`, dtype `torch.int64` (Row offsets).
  - `col`: Tensor of shape `[2552344]`, dtype `torch.int64` (Column indices).
  - `val`: Tensor of shape `[2552344]`, dtype `torch.float32` (Synaptic contact counts / edge weights).
  - `root_ids`: Tensor of shape `[23214]`, dtype `torch.int64` (Unique FlyWire 64-bit segment IDs).
  - `sign_neuron`: Tensor of shape `[23214]`, dtype `torch.int8` (+1 Excitatory Acetylcholine/Glutamate, -1 Inhibitory GABA).
  - `annot_group`: Anatomical neuropil annotation list (Olfactory, Mushroom Body, Central Complex, Descending Motor).

---

## 3. Neuromorphic Sensory-Motor Architecture
1. **Sensory Receptive Field (ORNs):** 2,281 Olfactory and Sensory neurons mapped to receive Boolean clause violation currents (Energy / Unsat penalty).
2. **Associative Integration:** Mushroom Body Kenyon cells (MB) and Lateral Horn interneurons providing Area-Restricted Foraging (ARS) and local micro-basin exploitation.
3. **Descending Motor Readout (DNs):** 1,411 Descending Motor Neurons whose membrane potentials threshold binary drug perturbation decisions ($\text{Drug} \in \{0, 1\}$).
