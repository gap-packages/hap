AI Policy

HAP's algorithms and design are human work, except where stated below. Up to version 1.79 no AI assistance was used, apart from one file, lib/CongruenceGroups/sl3voronoi.gi, produced with the help of ChatGPT.

From version 1.80 Claude (Anthropic) has assisted with improving, extending, correcting and testing code, and with documentation. Details are in CHANGES.md and in the commit history on GitHub.

Core GAP code is placed in the directory libAIE/ if Claude either did not start from an existing HAP file or substantially changed the structure of one. Where an original file exists it remains in lib/, possibly with small modifications. Smaller AI-assisted changes are made directly to the files in lib/. The C files src/anick.c and gk/resdriver.c were also written by Claude.

To load the files in lib/ in place of those in libAIE/, copy readOriginal.g to read.g. To revert, copy readAIE.g to read.g. The code as it was before Claude's involvement is available as HAP version 1.79.

All AI-assisted contributions are reviewed by the package author, who takes responsibility for them.

The directories lib/Orru/ and lib/Wunden/ are maintained independently and are not covered by this document.
