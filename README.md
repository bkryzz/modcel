<img width="130" src=https://github.com/user-attachments/assets/1e76c787-8494-41d4-93ee-a799ae8675c1 /> 
<!img width="200" src="https://github.com/user-attachments/assets/54fb86e4-f129-4bd0-8092-902baa056f78" />


Agent-based modeling of biological tissues (from the Latin <i><b>MOD</b>ulamen <b>CEL</b>lularum</i>, or "the rhythm of cells").

<b>MODCEL v2.5 is an AGENT-BASED biophysical simulation model</b> aimed at mathematically reconstructing and modeling 
tissue physiology starting from 2D image slices, possibly stacked in the 3rd dimension (for backward compatibility with 
versions ≤2.0, it also includes older modules for 3D simulation of e.g. spheroids or organoids with central symmetry.)

  The key intended target application is to input 2D representations of
  biological tissues, as typically resulting from a histological
  slide (section) or a clinical biopsy. The user can input a tissue map
  from a real sample with the embedded "imageproc" histology analyzer, or
  build their own tissue model to imitate a realistic pattern or create an entirely
  arbitrary starting condition.

  Biochemical equations for metabolite evolution can be prepared in the "interpreter"
  module, using a domain-specific natural language that translates coded words into equations
  according to a predefined set of rules, without need for direct coding by the user.

  The geometry and physics allows a 3D representation, however taking advantage (with respect to other softwares) of a <b>layered</b> tissue structure, that better approaches the architecture of most living tissues. This is the meaning of "2.5", a 3rd dimension that is seen as a stacking of 2D layers.
  
  The main module MODLOG (the number-crunching F90 engine) treats a population of cells/agents that
  evolve in time and space according to a set of Markovian rules and 
  internal chemical evolution of a prescribed set of metabolites. 
  Chemical species can be assigned as fixed on the grid, or transported and diffused by the fluids (air, blood, lymph...).
  Cell-cell and cell-fluid exchanges are regulated by a basic model of advection-diffusion
  equations.
  
  The following features decribe the cell/agent population:

  - <b>Discrete:</b> models an assembly of individual cells/agents living on a predefined lattice

  - <b>Continuous:</b> models Navier-Stokes fluid flow in blood and other 
  fluid capillaries (e.g., bile, lymph...) 

  - <b>Multistate:</b> each cell/agent evolves by probabilistic Markov chain through discrete states,
  e.g., from “healthy” to "diseased" (with progressive states) to “dead”.

<p align="center">
  <img width="640" alt="dynamics" src="https://github.com/user-attachments/assets/1a7d61df-d129-42fe-ae6e-18101d5ae384" />
<br>
    <em> Evolution in time of the structure of a liver sinusoid. Blue regions indicate blood flow, sandwiched between layers of hepatocytes. Pink centers are Kupffer cells. Purple centers are Hepatic stellate cells. </em>
</p>

MODCEL is written with a mix of Python for the user-interaction parts
(creating and managing input files and cell configs, creating and
managing 2D maps and xy-plots of interesting quantities, etc...), and
Fortran90 for the computationally-intensive parts.

----- VERSION 2.0 was 2D/3D WITH SQ/CUB or VORONOI space. It included an attempt 
at OpenMP parallelization.

----- VERSION 2.4 included the <a href="https://github.com/julesghub/FEM2D">FEM2D Navier-Stokes solver</a> by
      J. Burkard to describe fluid flow in capillaries and ducts. In the most recent version this part has been now superseded by the <i>multigrid</i> structure and the related OpenMP-based solvers.

----- VERSION 2.4.2 opened to compatibility with <a href="https://github.com/opencor/opencor">OpenCOR</a> chemical models according to CellML scripting. We plan to include a more general parser to read more various formats (e.g. from COPASI).

----- Starting with version >2.5 the model has turned yet more general: arbitrary number of cell types, metabolites, border agents, Boolean logic, and more.

<p align="center">
  <img width="640" alt="imageproc" src="https://github.com/user-attachments/assets/305acf37-7375-4d90-9134-88d05e7b6a80" />
<br>
    <em> The main window of the</em> imageproc <em> image analysis module to generate input structures for the ModLog simulation of tissue evolution. </em>
</p>

<p align="center">
  <img width="640" alt="rateeq" src="https://github.com/user-attachments/assets/0e79e61f-b1b7-4354-a47e-3ff55565394f" />
<br>
    <em> The main window of the</em> interpreter <em> module to generate the biochemical equations for each cell type in the simulation. </em>
</p>


---------------------------------------------------------------------------

The version 1.0 of MODLOG was at the origin of this work:
M. Tomezak, C. Abbadie, E. Lartigau, F. Cleri, <a href="https://www.sciencedirect.com/science/article/abs/pii/S0022519315005160">A biophysical model of cell evolution after cytotoxic treatments: Damage, repair and cell response</a>, J. Theor. Biol. <bf>389</bf>, 149-158 (2016)

The version 2.0 of MODLOG was used in this work:
F. Cleri, <a href="https://link.springer.com/article/10.1140/epje/i2019-11878-7">Agent-based model of multicellular tumor spheroid evolution including cell metabolism</a>, Eur. J. Phys. E: Soft Matter Biol. Phys. <bf>42</bf>, 112 (2019)

A variant thereof was used in this work:
L. Terrassoux et al., <a href="https://onlinelibrary.wiley.com/doi/full/10.1002/smll.202505343">Novel Diffuse Midline Glioma-on-Chip Recapitulating Tumor Biophysical Microenvironment to Assess the Heterogeneity of Response to Therapies</a>, Small e05343, (2025)


