#!/usr/bin/env python
# coding: utf-8

################################################# NOTES ################################################
#              Script for making quick PNG images of a pseudo color plots in visit.
########################################################################################################

import os,sys

# OUTPUT_DIRECTORY = "data"

if "visit" not in sys.modules:
    print( "Script needs to invoked in the output directory, AND be invoked using the command:")
    print()
    print( "     visit -cli -nowin -s visit_png_plots.py  <vtk-filename>  <fieldname-for-pseudocolor-plot> ")
    print()
    print( "See: https://visit-dav.github.io/visit-website/index.html")
    print()
    print( "Note: to handle multiple  vtu files use bash command:")
    print()
    print( '     for f in *.vtu; do  visit-cli -nowin -s visit_png_plots.py $f <fieldname-for-pseudocolor-plot> ; done')
    print()
    sys.exit()

# try:
#     os.chdir( os.getcwd() + "/" + OUTPUT_DIRECTORY) 
# except (FileNotFoundError, NotADirectoryError, PermissionError) as e:
#     print(f"Error: cannot change directory to: " + OUTPUT_DIRECTORY)
#     sys.exit()

wholefile = os.getcwd() + "/" + sys.argv[-2]
fieldname = sys.argv[-1]
print( wholefile, fieldname)

OpenDatabase(wholefile)
AddPlot("Pseudocolor", fieldname)
DrawPlots()
t = SaveWindowAttributes()
t.fileName = "visit-" + sys.argv[-2] 
SetSaveWindowAttributes(t)
n = SaveWindow()
print(n)
quit()



