# spiffe

**spiffe** is a 2.5-dimensional particle-in-cell (PIC) code developed at the Advanced Photon Source (APS) for the design and simulation of radio-frequency (RF) guns. This software is tailored to model the behavior of charged particles under the influence of electromagnetic fields, with a particular focus on the dynamics within RF guns. **spiffe** generates particle output files in the SDDS (Self-Describing Data Sets) format, which can be directly read and analyzed by the **[elegant](https://github.com/rtsoliday/elegant)** software for downstream beamline simulations and analysis.

## Overview
**spiffe** is designed to assist researchers and engineers in the field of accelerator physics by providing a computational tool to simulate and optimize RF gun designs. Its 2.5D approach strikes a balance between computational efficiency and the accuracy needed to capture essential physics, making it a valuable resource for studying particle dynamics in RF-driven systems.

## Installation

For prebuilt packages and setup instructions, use the APS guide for
[Windows](https://www.aps.anl.gov/Accelerator-Operations-Physics/Software/installationGuide_WIN32),
[Linux](https://www.aps.anl.gov/Accelerator-Operations-Physics/Software/installationGuide_Linux), or
[macOS](https://www.aps.anl.gov/Accelerator-Operations-Physics/Software/installationGuide_OSX).

### Standalone Windows build

Install Git, Visual Studio 2022 with **Desktop development with C++**, and
64-bit Cygwin with the GNU Make package. The standalone build uses MSVC
and OpenMP. It requires neither MPI nor the legacy OAG build rules.

Open the **x64 Native Tools Command Prompt for VS 2022** in an empty
directory. Keep the three repositories side by side and clone with full
history so the build can determine the Git revision. These commands select
spiffe 4.11.0 and SDDS 6.0.0 and assume Cygwin is in `C:\cygwin64`.

```bat
git clone --branch SDDS-6.0.0 https://github.com/rtsoliday/SDDS.git
git clone https://github.com/rtsoliday/gsl.git
git clone --branch spiffe-4.11.0 https://github.com/rtsoliday/spiffe.git
cd spiffe
set "PATH=%CD%\..\SDDS\bin\Windows-x86_64;%PATH%;C:\cygwin64\bin"
set "LIB=%CD%\..\SDDS\lib\Windows-x86_64;%LIB%"
set "INCLUDE=%CD%\..\gsl;%INCLUDE%"
where cl
where link
```

Check that both commands list the Microsoft tools first. In particular,
Cygwin's `link.exe` must come after the Microsoft linker on `PATH`.
Then build from the top of the spiffe repository.

```bat
C:\cygwin64\bin\make.exe
bin\Windows-x86_64\spiffe.exe
```

Make builds GSL and the required SDDS components before compiling spiffe.
Keep `SDDS\bin\Windows-x86_64` on `PATH` so Windows can find the SDDS DLLs.
Running spiffe without an input file prints usage and a missing-input error.

## Usage
**spiffe** operates by reading an input file that defines the simulation parameters, such as the RF gun geometry, electromagnetic field configurations, particle source properties, and boundary conditions. Once the simulation is executed, **spiffe** produces output files in the SDDS format, which can be post-processed using **elegant** or other SDDS-compatible tools.

A typical workflow might look like this:

1. Prepare an input file with the necessary simulation parameters.

2. Run the **spiffe** executable with the input file.

3. Analyze the resulting SDDS output files with **elegant**.

For detailed instructions on creating input files, running simulations, and interpreting outputs, please consult the **[spiffe manual](https://ops.aps.anl.gov/manuals/spiffe_latest/spiffe.html)**.

## Documentation

The [spiffe manual](https://ops.aps.anl.gov/manuals/spiffe_latest/spiffe.html)
describes simulation commands, input parameters and output files.

## Contributing
**spiffe** is hosted on GitHub, and contributions from the community are welcome. If you encounter bugs, have suggestions for enhancements, or wish to contribute features, please:
- Open an issue on the GitHub repository to report problems or propose ideas.
- Submit a pull request with your changes for review.

Your feedback and contributions can help improve **spiffe** for the broader accelerator physics community.

## Authors
- M. Borland
- R. Soliday
- H. Shang

## Acknowledgments
This project is developed and maintained by **[Accelerator Operations & Physics](https://www.aps.anl.gov/Accelerator-Operations-Physics)** at the **Advanced Photon Source** at **Argonne National Laboratory**.

For more details, visit the official **[SDDS documentation](https://www.aps.anl.gov/Accelerator-Operations-Physics/Documentation)**.
