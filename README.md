[![Build Status](https://github.com/gap-packages/hap/workflows/CI/badge.svg?branch=master)](https://github.com/gap-packages/hap/actions?query=workflow%3ACI+branch%3Amaster)
[![Code Coverage](https://codecov.io/github/gap-packages/hap/coverage.svg?branch=master&token=)](https://codecov.io/gh/gap-packages/hap)

# The HAP package for group cohomology and related functors

(C) Graham Ellis

HAP is a package for some calculations in elementary algebraic topology and
the cohomology of groups. The initial focus of the library was on computations 
related to the cohomology of finite and infinite groups, with particular 
emphasis on integral coefficients. The focus has since broadened to include 
Steenrod algebras of finite groups, Bredon homology, cohomology of simplicial 
groups, and general computations in algebraic topology relating to finite 
CW-complexes, covering spaces, knots, knotted surfaces, and topics such as
 persistent homology arising in topological data analysis. A full description 
of the library can be found at https://gap-packages.github.io/hap/ .

HAP is written almost entirely in the GAP language. A few of HAP's (optional)
functions rely on Polymake software (available from
www.math.tu-berlin.de/polymake/) which should be installed so that it starts
using the command "polymake" at the Linux prompt. A few (optional) 
functions rely on Singular software (available from 
https://www.singular.uni-kl.de/) which should be installed so that it starts 
using the command "singular" at the Linux prompt. A few (optional) functions
rely on Graphviz software (available from http://www.graphviz.org/). A few
(optional) functions rely on Asymptote software (available from 
https://asymptote.sourceforge.io/) which should be installed so that it starts 
using the command "asy" at the Linux prompt.

Please send your bug reports to graham.ellis(at)nuigalway.ie .


## Installing HAP

On a Linux machine with GAP (and optionally Polymake) installed, the HAP
library can be loaded as follows:

* First download the file hap1.79.tar.gz to the subdirectory "pkg/" of GAP. (If
you don't have access to this, then create a directory "pkg" in your home
directory and download the file there.)

* Change to directory "pkg/" and type "gunzip hap1.79.tar.gz" followed by
"tar -xvf hap1.79.tar" .

* Start GAP. (If you have created "pkg" in your home directory then start GAP
with the command "gap -l 'path/homedir;' "   where path/homedir is the path to
your home directory.)

* In GAP type " LoadPackage("HAP"); " .

* Help on HAP can be found on the HAP home page (a version of which is
included in directory "pkg/Hap1.79/www" of this distribution).

* Performance of the function ResolutionAnick can be enhanced by compiling a C
component for it.  To do this, change to the HAP directory inside "pkg/" and 
type "./configure" followed by "make". (If GAP is not installed two directories
above HAP, type "./configure path/to/gap" instead, where path/to/gap is the 
directory containing GAP.) This needs a C compiler. Restart GAP afterwards so 
that the compiled code is loaded with HAP.

* The function ResolutionPrimePowerGroup allows for the option of using a 
Groebner basis algorithm of Simon King and David Green. To enable this option, 
first run "./configure" in the HAP directory as above, and then type 
"sh gk/install-groebner.sh". The script downloads Green and King's C code from
 https://github.com/simon-king-jena/SharedMeatAxe and https://github.com/sagemath/modular_resolution 
(both released under the GNU General Public License), and compiles it into the
directory "gk/install". It needs an internet connection, git, a C compiler, 
make, autoconf, automake and libtool, and takes about a minute. It can be run 
at any time after installing HAP, and run again later to update the code.
