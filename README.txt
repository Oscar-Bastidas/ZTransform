How to run program: java -cp Ztransform-1.0-SNAPSHOT.jar program.ZTransformAnalysis lower upper samplingRate

This program analyzes a time-domain signal (idealized for my analyses as coming from protein data in the process
of equilibration) and determines when that signal reaches steady state by analyzing the Z-transform (i.e. discrete
Laplace) of the data.  Input data is in the form of several text files each housing time domain data.  The reason the
program is set up to handle multiple such files is because the program is idealized as processing a signal from
different parts of the protein at once such as multiple dihedral angles (i.e. one file is a specific residue and that file's
contents are that given residue's phi or psi angle values documented throughout the length of the simulation: if there
were 200 nanoseconds worth of time, there will be 200 individual lines of data in said residue file).  Connection to a
databases is included in this code since there are future ideas I'd like to explore.

User provides three parameters to run the program: 1) a lower starting file number, 2) an upper ending file number 
and 3) the sampling rate in seconds (NOT Hertz) for what the program should proccess
