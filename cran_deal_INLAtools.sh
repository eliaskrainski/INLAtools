rm -rf ~/temp/INLAtools*
mkdir ~/temp/INLAtools/
cp -r DESCRIPTION NAMESPACE R/ man/ demo/ ~/temp/INLAtools/
mkdir ~/temp/INLAtools/src/
cd src
cp INLAtools.h INLAtools.c INLAtools_init.c cgeneric.h cgeneric_get.c generic_generic0.c cgeneric_kronecker.c cgeneric_Mmodel.c Makevars ~/temp/INLAtools/src/
#cd vignettes/
#mkdir ~/temp/INLAtools/vignettes/
#cp cgenericKronecker.pdf cgenericKronecker.pdf.asis ~/temp/INLAtools/vignettes/
#cd ~/temp/INLAtools/vignettes/
#R -e "tools::compactPDF('cgenericKronecker.pdf', gs_quality = 'ebook')"
#cd ../../
cd ~/temp/
R CMD build INLAtools
R CMD check INLAtools_*.tar.gz --as-cran


