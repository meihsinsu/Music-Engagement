# ----------------------------------------------------------------------------------------------------------------------
# Program: oneIFASEhx_cTP.R 
#  Author: Hermine Maes
#    Date: 01 30 2026
#
# Estimating IFASE for continuous Twin-Parent Data with Covariate - Social Homogamy
# Matrix style model - Raw data - Continuous data - Univariate case only
# -------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|

# Load Library
require(OpenMx)
require(umx)
source('miFunctions.R')
mxOption( NULL, "Default optimizer", "SLSQP" )
options(width=145)


# ----------------------------------------------------------------------------------------------------------------------
# PREPARE DATA

# Load Data
data      <- readRDS('Data.Rds') # fill in with your data

# Select Variables for Analysis
vars      <- c('me') # fill in with your variable
nv        <- 1      # number of variables
ntv       <- 4      # number of variables for analysis
selVars   <- paste0(vars,c(rep("S1",nv),rep("S2",nv),rep("Fa",nv),rep("Mo",nv)) )
covVars   <- c("sex1","sex2")

# Recode Missing Covariate to Non-missing Value
data$sex1 <- ifelse(is.na(data$me16S1) & is.na(data$sex1), 9, data$sex1)
data$sex2 <- ifelse(is.na(data$me16S2) & is.na(data$sex2), 9, data$sex2)

# Select Data for Analysis
mzpData   <- subset(data, type=="mz", c(selVars,covVars) ) #c(selVars,covVars))
dzpData   <- subset(data, type=="dz", c(selVars,covVars) ) #c(selVars,covVars))
fspData   <- subset(data, type=="fs", c(selVars,covVars))
aspData   <- subset(data, type=="as", c(selVars,covVars))
abpData   <- subset(data, type=="ab", c(selVars,covVars))

# Generate Descriptive Statistics
psych::describe(mzpData)
psych::describe(dzpData)
colMeans(mzpData,na.rm=TRUE)
colMeans(dzpData,na.rm=TRUE)
cor(mzpData,use="complete")
cor(dzpData,use="complete")

# Set Starting Values
svx       <- 0.1    # start value for means
svs       <- 0.7    # start value for variance
svb       <- 0.01   # start value for regressions
svp       <- 0.4    # start value for path coefficient
sve       <- 0.5    # start value for path coefficient for e
svu       <- 1      # unit start value
svn       <- 0.01   # non-zero start value

# ----------------------------------------------------------------------------------------------------------------------
# PREPARE MODEL

# Create Matrices for Expected Mean Matrices
meanTZP   <- mxMatrix( type="Full", nrow=1, ncol=ntv, free=TRUE, values=svx, labels=c(rep("xKiTZ",2),"xFa","xMo"), name="meanTZP" )
meanFSP   <- mxMatrix( type="Full", nrow=1, ncol=ntv, free=TRUE, values=svx, labels=c(rep("xKiFS",2),"xFa","xMo"), name="meanFSP" )
meanASP   <- mxMatrix( type="Full", nrow=1, ncol=ntv, free=TRUE, values=svx, labels=c(rep("xKiAS",2),"xFa","xMo"), name="meanASP" )
meanABP   <- mxMatrix( type="Full", nrow=1, ncol=ntv, free=TRUE, values=svx, labels=c("xKiAS","xKiFS","xFa","xMo"), name="meanABP" )

# Create Matrices for Covariates and Regression Coefficients
defSex1   <- mxMatrix( type="Full", nrow=1, ncol=1, free=FALSE, labels="data.sex1", name="defSex1" )
defSex2   <- mxMatrix( type="Full", nrow=1, ncol=1, free=FALSE, labels="data.sex2", name="defSex2" )
pathBs    <- mxMatrix( type="Full", nrow=1, ncol=1, free=T, values=0, labels="b11", name="bs" )
emeanTZP  <- mxAlgebra( expression= meanTZP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanTZP" )
emeanFSP  <- mxAlgebra( expression= meanFSP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanFSP" )
emeanASP  <- mxAlgebra( expression= meanASP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanASP" )
emeanABP  <- mxAlgebra( expression= meanABP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanABP" )

# Create Matrices for Parameters
pathA     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svp, label="a11", ubound=1, name="a" )            # additive genetic path
pathC     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svp, label="c11", ubound=1, name="c" )            # shared environment
pathE     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=sve, label="e11", lbound=.0001, name="e" )        # unique environment
pathT     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=sve, label="t11", lbound=.0001, name="t" )        # twin-specific
pathI     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svn, label="i11", name="i" )                      # assortment
pathS     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svp, label="s11", ubound=1, name="s" )            # non-parental shared environment
pathF     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svn, label="f11", lbound=-10, ubound=1, name="f" )# familial shared environment=cultural transmission
																													   
#covA      <- mxMatrix( type="Symm", nrow=1, ncol=1, free=TRUE, value=svu, label="A11", lbound=.0001, name="cA" )       # additive genetic variance
covC      <- mxMatrix( type="Symm", nrow=1, ncol=1, free=FALSE, value=svu, label="C11", name="cC" )                    # shared environment variance
covP      <- mxMatrix( type="Symm", nrow=1, ncol=1, free=TRUE, value=svu, label="P11", name="V" )                      # phenotypic variance

# Create Algebra for Expected Correlations between Relatives  
covF      <- mxAlgebra( expression= 2*f*(1+i)*f, name="cF")                                                            # familial environment covariance
#covAs     <- mxAlgebra( expression= .5*(cA + cA)*.5, name="cAs" )                                      				   # genetic covariance siblings
covMZ     <- mxAlgebra( expression= a*a + c*cC*c + t*t, name="cMZ" )                                                   # covariance MZ twins
covDZ     <- mxAlgebra( expression= .5*a*a + c*cC*c + t*t, name="cDZ" )                                                # covariance DZ twins
covFS     <- mxAlgebra( expression= .5*a*a + c*cC*c, name="cFS" )                                          			   # covariance full siblings
covAS     <- mxAlgebra( expression= c*cC*c, name="cAS" )                                                         	   # covariance adoptive siblings
covMF     <- mxAlgebra( expression= c*i*c, name="cMF" )                                                                # covariance spouses
covPO     <- mxAlgebra( expression= .5*a*a + c*(1+i)*f*c, name="cPO" )	                                               # covariance parent-offspring
covAO     <- mxAlgebra( expression= c*(1+i)*f*c, name="cAO" )                                                          # covariance adoptive parent-offspring

# Create Constraint for Variances across Generations
#conA      <- mxConstraint( cA== cAs + .5, name="conA" )                                                                # constraint on genetic covariance 
conC      <- mxConstraint( cC== cF + s, name="conC")                                                                   # constraint on environmental covariance
conP      <- mxConstraint( V== a*a + c*c + e*e + t*t, name="conP" )                                                    # constraint on phenotypic variance                                 

# Create Algebra to Calculate Proportions of Variance, and Confidence Intervals
stVC      <- mxAlgebra( expression= cbind( a*a, c*c, e*e, t*t, c*cF*c, c*s*c, c*(2*f^2)*c, c*(2*f^2*i)*c) *1/V, name="stVC", 
					dimnames=list("stVC",c("VA","VC","VE","VT", "VCf", "VCs", "VCfo","VCfi")) )
ciVC      <- mxCI( "stVC" )

# Create Algebra for Blocks of Expected Variance/Covariance Matrices
cov2MZ    <- mxAlgebra( expression= rbind( cbind( V, cMZ), cbind( t(cMZ), V)), name="cov2MZ" )          # 2x2 block of MZ covariance
cov2DZ    <- mxAlgebra( expression= rbind( cbind( V, cDZ), cbind( t(cDZ), V)), name="cov2DZ" )          # 2x2 block of DZ covariance
cov2FS    <- mxAlgebra( expression= rbind( cbind( V, cFS), cbind( t(cFS), V)), name="cov2FS" )          # 2x2 block of full siblings
cov2AS    <- mxAlgebra( expression= rbind( cbind( V, cAS), cbind( t(cAS), V)), name="cov2AS" )          # 2x2 block of adoptive siblings
cov2AB    <- mxAlgebra( expression= rbind( cbind( V, cAS), cbind( t(cAS), V)), name="cov2AB" )          # 2x2 block of adoptive+biological siblings
cov2PO    <- mxAlgebra( expression= rbind( cbind(cPO, cPO),cbind( cPO, cPO)),  name="cov2PO" )          # 2x2 block of parent-offspring covariance
cov2AO    <- mxAlgebra( expression= rbind( cbind(cAO, cAO),cbind( cAO, cAO)),  name="cov2AO" )          # 2x2 block of adoptive parent-offspring covariance
cov2APO   <- mxAlgebra( expression= rbind( cbind(cAO, cAO),cbind( cPO, cPO)),  name="cov2APO" )         # 2x2 block of adop-bio parent-offspring covariance
cov2MF    <- mxAlgebra( expression= rbind( cbind( V, cMF), cbind( t(cMF), V)), name="cov2MF" )          # 2x2 block of spousal covariance

# Create Algebra for Expected Variance/Covariance Matrices:  t1 t2 fa mo
ecovMZP   <- mxAlgebra( expression= rbind( cbind( cov2MZ, cov2PO), cbind( t(cov2PO), cov2MF)), name="ecovMZP" ) 
ecovDZP   <- mxAlgebra( expression= rbind( cbind( cov2DZ, cov2PO), cbind( t(cov2PO), cov2MF)), name="ecovDZP" ) 
ecovFSP   <- mxAlgebra( expression= rbind( cbind( cov2FS, cov2PO), cbind( t(cov2PO), cov2MF)), name="ecovFSP" ) 
ecovASP   <- mxAlgebra( expression= rbind( cbind( cov2AS, cov2AO), cbind( t(cov2AO), cov2MF)), name="ecovASP" ) 
ecovABP   <- mxAlgebra( expression= rbind( cbind( cov2AB, cov2APO),cbind( t(cov2APO),cov2MF)), name="ecovABP" ) 

# Create Data Objects for Multiple Groups
dataMZP   <- mxData( observed=mzpData, type="raw" )
dataDZP   <- mxData( observed=dzpData, type="raw" )
dataFSP   <- mxData( observed=fspData, type="raw" )
dataASP   <- mxData( observed=aspData, type="raw" )
dataABP   <- mxData( observed=abpData, type="raw" )

# Create Expectation Objects for Multiple Groups
expMZP    <- mxExpectationNormal( covariance="ecovMZP", means="emeanTZP", dimnames=selVars ) 
expDZP    <- mxExpectationNormal( covariance="ecovDZP", means="emeanTZP", dimnames=selVars ) 
expFSP    <- mxExpectationNormal( covariance="ecovFSP", means="emeanFSP", dimnames=selVars ) 
expASP    <- mxExpectationNormal( covariance="ecovASP", means="emeanASP", dimnames=selVars ) 
expABP    <- mxExpectationNormal( covariance="ecovABP", means="emeanABP", dimnames=selVars ) 
funML     <- mxFitFunctionML()

# Create Model Objects for Multiple Groups
pars      <- list( funML, pathBs, pathA, pathC, pathE, pathT, pathS, pathI, pathF, covF, covC, covP,
				   covMZ, covDZ, covFS, covAS, covMF, covPO, covAO, cov2PO, cov2AO, cov2APO, cov2MF, stVC )
def       <- c( defSex1, defSex2 )
modMZP    <- mxModel( pars, emeanTZP, def, meanTZP, cov2MZ, ecovMZP, dataMZP, expMZP, name="MZP" ) 
modDZP    <- mxModel( pars, emeanTZP, def, meanTZP, cov2DZ, ecovDZP, dataDZP, expDZP, name="DZP" ) 
modFSP    <- mxModel( pars, emeanFSP, def, meanFSP, cov2FS, ecovFSP, dataFSP, expFSP, name="FSP" ) 
modASP    <- mxModel( pars, emeanASP, def, meanASP, cov2AS, ecovASP, dataASP, expASP, name="ASP" ) 
modABP    <- mxModel( pars, emeanABP, def, meanABP, cov2AB, ecovABP, dataABP, expABP, name="ABP" ) 
multi     <- mxFitFunctionMultigroup( c("MZP","DZP","FSP","ASP","ABP") )


# Build Model with Confidence Intervals
modIFASEh <- mxModel( "IFASEcx_cTP", pars, conC, conP, modMZP, modDZP, modFSP, modASP, modABP, multi, ciVC )

# ----------------------------------------------------------------------------------------------------------------------
# RUN MODELS

# Run IFASE Model
fitIFASEh <- mxTryHard(modIFASEh, intervals=TRUE)
bootFASEh <- mxBootstrap(fitIFASEh, replications=1000)
summary(bootFASEh, verbose=T)
summary(fitIFASEh)

#mxCheckIdentification(fitIFASEh)

# Print Goodness-of-fit Statistics & Parameter Estimates
fitGofs(fitIFASEh); fitECIs(fitIFASEh, fitIFASEh$stVC)                                                                 # testing IFASE model


# Run Submodels
fit_FASE  <- mxRun( omxSetParameters( fitIFASEh, labels="i11", free=FALSE, values=0, name="_FASE" ), intervals=T )
fitI_ASE  <- mxRun( omxSetParameters( fitIFASEh, labels="f11", free=FALSE, values=0, name="I_ASE" ), intervals=T )
fitIF_SE  <- mxRun( omxSetParameters( fitIFASEh, labels="a11", free=FALSE, values=0, name="IF_SE" ), intervals=T )
fitIFA_E  <- mxRun( omxSetParameters( fitIFASEh, labels="s11", free=FALSE, values=0, name="IFA_E" ), intervals=T )
fitIF__E  <- mxRun( omxSetParameters( fitIFASEh, labels=c("a11","s11"), free=FALSE, values=0, name="IF__E" ), intervals=T )
fitI_A_E  <- mxRun( omxSetParameters( fitIFASEh, labels=c("f11","s11"), free=FALSE, values=0, name="I_A_E" ), intervals=T )
fitI__SE  <- mxRun( omxSetParameters( fitIFASEh, labels=c("a11","f11"), free=FALSE, values=0, name="I__SE" ), intervals=T )
fitI___E  <- mxRun( omxSetParameters( fitIFASEh, labels=c("f11","a11","s11"), free=FALSE, values=0, name="____E" ), intervals=T )

# Print Submodel Goodness-of-fit Statistics & Parameter Estimates
fitGofs(fit_FASE); fitECIs(fit_FASE,fit_FASE$stVC)                                                                     # testing I significance
fitGofs(fitI_ASE); fitECIs(fitI_ASE,fitI_ASE$stVC)                                                                     # testing F significance
fitGofs(fitIF_SE); fitECIs(fitIF_SE,fitIF_SE$stVC)                                                                     # testing A significance
fitGofs(fitIFA_E); fitECIs(fitIFA_E,fitIFA_E$stVC)                                                                     # testing S significance
fitGofs(fitIF__E); fitECIs(fitIF__E,fitIF__E$stVC)                                                                     # testing AS significance
fitGofs(fitI_A_E); fitECIs(fitI_A_E,fitI_A_E$stVC)                                                                     # testing FS significance
fitGofs(fitI__SE); fitECIs(fitI__SE,fitI__SE$stVC)                                                                     # testing FA significance
fitGofs(fitI___E); fitECIs(fitI___E,fitI___E$stVC)                                                                     # testing FAS significance

# Print Comparative Fit Statistics
mxCompare( fitIFASEh, nested <- list(fit_FASE, fitI_ASE, fitIF_SE, fitIFA_E, fitIF__E, fitI_A_E, fitI__SE, fitI___E ) )
print( cbind( rbind(fitIFASEh$name, fit_FASE$name, fitI_ASE$name, fitIF_SE$name, fitIFA_E$name, fitIF__E$name, fitI_A_E$name, fitI__SE$name, fitI___E$name ),
 round( rbind(fitIFASEh$stVC$result, fit_FASE$stVC$result, fitI_ASE$stVC$result, fitIF_SE$stVC$result, fitIFA_E$stVC$result, fitIF__E$stVC$result, fitI_A_E$stVC$result, fitI__SE$stVC$result, fitI___E$stVC$result),4) ), quote=F)

# ----------------------------------------------------------------------------------------------------------------------

