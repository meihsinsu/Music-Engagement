# ----------------------------------------------------------------------------------------------------------------------
# Program: oneIFASTEx_cTAP.R 
#  Author: Hermine Maes
#    Date: 01 30 2026
#
# Estimating IFASTE for continuous Twin-Sibling-Parent Data with Covariate - Phenotypic Assortment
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
mzpData   <- subset(data, type=="mz", c(selVars,covVars))
dzpData   <- subset(data, type=="dz", c(selVars,covVars))
fspData   <- subset(data, type=="fs", c(selVars,covVars))
aspData   <- subset(data, type=="as", c(selVars,covVars))
abpData   <- subset(data, type=="ab", c(selVars,covVars))

# Generate Descriptive Statistics
psych::describe(mzpData)
psych::describe(dzpData)
psych::describe(fspData)
psych::describe(aspData)
psych::describe(abpData)
colMeans(mzpData,na.rm=TRUE)
colMeans(dzpData,na.rm=TRUE)
colMeans(fspData,na.rm=TRUE)
colMeans(aspData,na.rm=TRUE)
colMeans(abpData,na.rm=TRUE)
cor(mzpData,use="complete")
cor(dzpData,use="complete")
cor(fspData,use="complete")
cor(aspData,use="complete")
cor(abpData,use="complete")

# Set Starting Values
svx       <- 0.1    # start value for means
svs       <- 0.8    # start value for standard deviation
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

# Create Matrices for Covariates and linear Regression Coefficients
defSex1   <- mxMatrix( type="Full", nrow=1, ncol=1, free=FALSE, labels=c("data.sex1"), name="defSex1" )
defSex2   <- mxMatrix( type="Full", nrow=1, ncol=1, free=FALSE, labels=c("data.sex2"), name="defSex2" )
pathBs    <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, values=svb, labels=c("b11"), name="bs" )
emeanTZP  <- mxAlgebra( expression= meanTZP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanTZP" )
emeanFSP  <- mxAlgebra( expression= meanFSP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanFSP" )
emeanASP  <- mxAlgebra( expression= meanASP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanASP" )
emeanABP  <- mxAlgebra( expression= meanABP + cbind(defSex1%*%bs, defSex2%*%bs, 0,0), name="emeanABP" )

# Create Matrices for Parameters
pathA     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svp, label="a11", ubound=1, name="a" )            # additive genetic path
pathS     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svp, label="s11", ubound=1, name="s" )            # non-parental shared environment
pathT     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svp, label="t11", ubound=1, name="t" )            # twin-specific shared environment
pathE     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=sve, label="e11", lbound=.0001, name="e" )        # unique environment
pathI     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svn, label="i11", name="i" )                      # assortment
pathF     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svn, label="f11", lbound=-10, ubound=1, name="f" )# familial shared environment
                                                                                                                       # =cultural transmission
covA      <- mxMatrix( type="Symm", nrow=1, ncol=1, free=TRUE, value=svu, label="A11", lbound=.0001, name="cA" )       # additive genetic variance
covF      <- mxMatrix( type="Symm", nrow=1, ncol=1, free=TRUE, value=svn, label="F11", name="cF" )                     # shared environment variance
covAF     <- mxMatrix( type="Full", nrow=1, ncol=1, free=TRUE, value=svn, label="AF11", name="cAF" )                   # gene x environment covariance
covP      <- mxMatrix( type="Symm", nrow=1, ncol=1, free=TRUE, value=svu, label="P11", name="V" )                      # phenotypic variance

# Create Algebra for Expected Correlations between Relatives  
covAP     <- mxAlgebra( expression= cA*a + cAF*1, name="cAP" )                                                         # genotype-phenotype covariance
covGE     <- mxAlgebra( expression= a*cAF*1 + 1*cAF*a, name="cGE" )                                                    # gene x environment covariance
covAs     <- mxAlgebra( expression= .5*(cA + cA + cAP*(i+i)*cAP)*.5, name="cAs" )                                      # genetic covariance siblings
covMZ     <- mxAlgebra( expression= a*cA*a + 1*cF*1 + s*s + t*t + cGE, name="cMZ" )                                    # covariance MZ twins
covDZ     <- mxAlgebra( expression= a*cAs*a + 1*cF*1 + s*s + t*t + cGE, name="cDZ" )                                   # covariance DZ twins
covFS     <- mxAlgebra( expression= a*cAs*a+ 1*cF*1 + s*s + cGE, name="cFS" )                                          # covariance full siblings
covAS     <- mxAlgebra( expression= 1*cF*1 + s*s, name="cAS" )                                                         # covariance adoptive siblings
covMF     <- mxAlgebra( expression= V*i*V, name="cMF" )                                                                # covariance spouses
covPO     <- mxAlgebra( expression= (1+V*i)*cAP*.5*a + (V+cMF)*f*1, name="cPO" )                                       # covariance parent-offspring
covAO     <- mxAlgebra( expression= (V+cMF)*f*1, name="cAO" )                                                          # covariance adoptive parent-offspring
covQ      <- mxAlgebra( expression= V - cGE, name="Q" )                                                                # total variance minus gxe

# Create Constraint for Variances across Generations
conA      <- mxConstraint( cA== cAs + .5, name="conA" )                                                                # constraint on genetic covariance 
conF      <- mxConstraint( cF== f*(V + V + cMF + cMF)*f, name="conF" )                                                 # constraint on environmental covariance
conAF     <- mxConstraint( cAF== .5*cAP* (f + f + (i+i)*V*f), name="conAF" )                                           # constraint on gxe covariance
conP      <- mxConstraint( V== a*cA*a+ 1*cF*1 + s*s + t*t + e*e + cGE, name="conP" )                                   # constraint on phenotypic variance

# Create Algebra to Calculate Proportions of Variance, and generate Confidence Intervals
stVC      <- mxAlgebra( expression= cbind( a*cA*a, 1*cF*1 + s*s + t*t, e*e, a*a, a*(cA-1)*a, 1*cF*1, s*s, t*t, cGE, 2*f^2*V, 2*f^2*cMF ) *1/V, name="stVC", 
						dimnames=list("stVC",c("VA","VC","VE","VAo","VAa","VCf","VCs","VCt","VGE", "VCfo","VCfi")) )
stQC      <- mxAlgebra( expression= cbind( a*cA*a, 1*cF*1 + s*s + t*t, e*e, a*a, a*(cA-1)*a, 1*cF*1, s*s, t*t, 2*f^2*V, 2*f^2*cMF ) *1/Q, name="stQC", 
						dimnames=list("stQC",c("VA","VC","VE","VAo","VAa","VCf","VCs","VCt", "VCfo","VCfi")) )
ciVC      <- mxCI( "stVC" )

# Create Algebra for Blocks of Expected Variance/Covariance Matrices
cov2MZ    <- mxAlgebra( expression= rbind( cbind( V, cMZ), cbind( t(cMZ), V)), name="cov2MZ" )                         # 2x2 block of MZ covariance
cov2DZ    <- mxAlgebra( expression= rbind( cbind( V, cDZ), cbind( t(cDZ), V)), name="cov2DZ" )                         # 2x2 block of DZ covariance
cov2FS    <- mxAlgebra( expression= rbind( cbind( V, cFS), cbind( t(cFS), V)), name="cov2FS" )                         # 2x2 block of full siblings
cov2AS    <- mxAlgebra( expression= rbind( cbind( V, cAS), cbind( t(cAS), V)), name="cov2AS" )                         # 2x2 block of adoptive siblings
cov2AB    <- mxAlgebra( expression= rbind( cbind( V, cAS), cbind( t(cAS), V)), name="cov2AB" )                         # 2x2 block of adoptive+biological siblings
cov2PO    <- mxAlgebra( expression= rbind( cbind( cPO, cPO), cbind( cPO, cPO)), name="cov2PO" )                        # 2x2 block of parent-offspring covariance
cov2AO    <- mxAlgebra( expression= rbind( cbind( cAO, cAO), cbind( cAO, cAO)), name="cov2AO" )                        # 2x2 block of adoptive parent-offspring covariance
cov2APO   <- mxAlgebra( expression= rbind( cbind( cAO, cAO), cbind( cPO, cPO)), name="cov2APO" )                       # 2x2 block of adop-bio parent-offspring covariance
cov2MF    <- mxAlgebra( expression= rbind( cbind( V, cMF), cbind( t(cMF), V)), name="cov2MF" )                         # 2x2 block of spousal covariance

# Create Algebra for Expected Variance/Covariance Matrices:  t1 t2 fa mo
ecovMZP   <- mxAlgebra( expression= rbind( cbind( cov2MZ, cov2PO), cbind( t(cov2PO), cov2MF)), name="ecovMZP" ) 
ecovDZP   <- mxAlgebra( expression= rbind( cbind( cov2DZ, cov2PO), cbind( t(cov2PO), cov2MF)), name="ecovDZP" ) 
ecovFSP   <- mxAlgebra( expression= rbind( cbind( cov2FS, cov2PO), cbind( t(cov2PO), cov2MF)), name="ecovFSP" ) 
ecovASP   <- mxAlgebra( expression= rbind( cbind( cov2AS, cov2AO), cbind( t(cov2AO), cov2MF)), name="ecovASP" ) 
ecovABP   <- mxAlgebra( expression= rbind( cbind( cov2AB, cov2APO), cbind( t(cov2APO), cov2MF)), name="ecovABP" ) 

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
pars      <- list( funML, pathBs, pathA, pathS, pathT, pathE, pathI, pathF, covA, covF, covAF, covP, covQ, covAP, covGE, covAs,
				   covMZ, covDZ, covFS, covAS, covMF, covPO, covAO, cov2PO, cov2AO, cov2APO, cov2MF, stVC, stQC )
def       <- c( defSex1, defSex2 )
modMZP    <- mxModel( pars, def, meanTZP, emeanTZP, cov2MZ, ecovMZP, dataMZP, expMZP, name="MZP" )
modDZP    <- mxModel( pars, def, meanTZP, emeanTZP, cov2DZ, ecovDZP, dataDZP, expDZP, name="DZP" )
modFSP    <- mxModel( pars, def, meanFSP, emeanFSP, cov2FS, ecovFSP, dataFSP, expFSP, name="FSP" )
modASP    <- mxModel( pars, def, meanASP, emeanASP, cov2AS, ecovASP, dataASP, expASP, name="ASP" )
modABP    <- mxModel( pars, def, meanABP, emeanABP, cov2AB, ecovABP, dataABP, expABP, name="ABP" )
multi     <- mxFitFunctionMultigroup( c("MZP","DZP","FSP","ASP","ABP") )

# Build Model with Confidence Intervals
modIFASTE <- mxModel( "IFASTEx_cTPFAB", pars, conA, conAF, conF, conP, modMZP, modDZP, modFSP, modASP, modABP, multi, ciVC )

# ----------------------------------------------------------------------------------------------------------------------
# RUN MODELS

# Run IFASTE Model
fitIFASTE <- mxTryHard(modIFASTE, intervals=TRUE)
bootFASTE <- mxBootstrap(fitIFASTE, replication=1000)
summary(bootFASTE)
summary(fitIFASTE, verbose=T)

#mxCheckIdentification(fitIFASTE)

# Print Goodness-of-fit Statistics & Parameter Estimates
fitGofs(fitIFASTE); fitECIs(fitIFASTE, fitIFASTE$stVC); fitEst2(fitIFASTE$stQC)                                        # testing IFASTE model

# Run Submodels
fit_FASTE <- mxRun( omxSetParameters( fitIFASTE, labels="i11", free=FALSE, values=0, name="_FASTE" ), intervals=T )
fitI_ASTE <- mxRun( omxSetParameters( fitIFASTE, labels="f11", free=FALSE, values=0, name="I_ASTE" ), intervals=T )
fitIF_STE <- mxRun( omxSetParameters( fitIFASTE, labels="a11", free=FALSE, values=0, name="IF_STE" ), intervals=T )
fitIFA_TE <- mxRun( omxSetParameters( fitIFASTE, labels="s11", free=FALSE, values=0, name="IFA_TE" ), intervals=T )
fitIFAS_E <- mxRun( omxSetParameters( fitIFASTE, labels="t11", free=FALSE, values=0, name="IFAS_E" ), intervals=T )
fitIFA__E <- mxRun( omxSetParameters( fitIFASTE, labels=c("s11","t11"), free=FALSE, values=0, name="IFA__E" ), intervals=T )
fitI__STE <- mxRun( omxSetParameters( fitIFASTE, labels=c("a11","f11"), free=FALSE, values=0, name="I__STE" ), intervals=T )
fitI_A__E <- mxRun( omxSetParameters( fitIFASTE, labels=c("f11","s11","t11"), free=FALSE, values=0, name="I_A__E" ), intervals=T )
fitI__S_E <- mxRun( omxSetParameters( fitIFASTE, labels=c("f11","a11","t11"), free=FALSE, values=0, name="I__S_E" ), intervals=T )
fitI____E <- mxRun( omxSetParameters( fitIFASTE, labels=c("f11","a11","s11","t11"), free=FALSE, values=0, name="_____E" ), intervals=T )

# Print Submodel Goodness-of-fit Statistics & Parameter Estimates
# ----------------------------------------------------------------------------------------------------------------------
fitGofs(fit_FASTE); fitECIs(fit_FASTE,fit_FASTE$stVC)                                                                  # testing I significance
fitGofs(fitI_ASTE); fitECIs(fitI_ASTE,fitI_ASTE$stVC)                                                                  # testing F significance
fitGofs(fitIF_STE); fitECIs(fitIF_STE,fitIF_STE$stVC)                                                                  # testing A significance
fitGofs(fitIFA_TE); fitECIs(fitIFA_TE,fitIFA_TE$stVC)                                                                  # testing S significance
fitGofs(fitIFAS_E); fitECIs(fitIFAS_E,fitIFAS_E$stVC)                                                                  # testing T significance
fitGofs(fitIFA__E); fitECIs(fitIFA__E,fitIFA__E$stVC)                                                                  # testing ST significance
fitGofs(fitI__STE); fitECIs(fitI__STE,fitI__STE$stVC)                                                                  # testing FA significance
fitGofs(fitI_A__E); fitECIs(fitI_A__E,fitI_A__E$stVC)                                                                  # testing FST significance
fitGofs(fitI__S_E); fitECIs(fitI__S_E,fitI__S_E$stVC)                                                                  # testing FAT significance
fitGofs(fitI____E); fitECIs(fitI____E,fitI____E$stVC)                                                                  # testing FAST significance

# Print Comparative Fit Statistics
mxCompare( fitIFASTE, nested <- list(fit_FASTE, fitI_ASTE, fitIF_STE, fitIFA_TE, fitIFAS_E, fitIFA__E, fitI__STE, fitI_A__E, fitI__S_E, fitI____E ) )
print( cbind( rbind(fitIFASTE$name, fit_FASTE$name, fitI_ASTE$name, fitIF_STE$name, fitIFA_TE$name, fitIFAS_E$name, fitIFA__E$name, fitI__STE$name, fitI_A__E$name, fitI__S_E$name, fitI____E$name ),
 round( rbind(fitIFASTE$stVC$result, fit_FASTE$stVC$result, fitI_ASTE$stVC$result, fitIF_STE$stVC$result, fitIFA_TE$stVC$result, fitIFAS_E$stVC$result, fitIFA__E$stVC$result, fitI__STE$stVC$result, fitI_A__E$stVC$result, fitI__S_E$stVC$result, fitI____E$stVC$result),4) ), quote=F)

# ----------------------------------------------------------------------------------------------------------------------




