*** Settings ***
Documentation       PhotoRedshiftEngine tests: sub-grid zPhot refinement, and the memory saving options for
...                 p(z) (float32 storage; returnPZ = False). These run offline, on synthetic galaxies made
...                 from one of the engine's SED templates at known redshifts that fall between grid points.
...
...                 Run from the repository root with:
...                 robot --outputdir tests/results tests/photoRedshiftEngine.robot
...
...                 Useful options:
...                 --variable ZCLUSTER_ROOT:/path      test a different source tree
Library             PhotoRedshiftEngineLibrary.py    ${ZCLUSTER_ROOT}
Suite Setup         Set Up Engine And Catalogs
Test Timeout        5 minutes


*** Variables ***
${ZCLUSTER_ROOT}        ${CURDIR}/..
${Z_STEP}               0.01
# Grid-point zPhot for these galaxies is wrong by 0.1-0.9 grid steps (median ~0.25); refined should do much better
${MAX_REFINED_ERR}      0.1


*** Test Cases ***
Refinement Recovers Gaussian Peak
    Peak Offset Should Recover Gaussian Peak    0.3
    Peak Offset Should Recover Gaussian Peak    -0.45

Refined zPhot Is Closer To True Redshift Than Grid
    ${grid_err}=    Median Abs Z Error In Grid Steps    ${GRID}
    ${refined_err}=    Median Abs Z Error In Grid Steps    ${REFINED}
    Should Be True    ${refined_err} < ${MAX_REFINED_ERR}
    Should Be True    ${refined_err} < ${grid_err} / 2

Refinement Only Moves zPhot Within Half A Grid Step
    Zphot Should Be On Grid    ${GRID}
    Zphot Should Be Within Half Grid Step    ${REFINED}    ${GRID}
    Catalogs Should Have Same Values    ${REFINED}    ${GRID}    odds

p(z) Is Stored As Normalised float32
    Pz Should Be Normalised Float32    ${REFINED}

returnPZ False Gives Same zPhot And Odds Without Keeping p(z)
    ${no_pz}=    Run Photo Zs    ${CATALOG}    returnPZ=False
    Catalog Should Not Have Pz    ${no_pz}
    Catalogs Should Have Same Values    ${no_pz}    ${REFINED}    zPhot    odds


*** Keywords ***
Set Up Engine And Catalogs
    Make Engine    z_step=${Z_STEP}
    ${catalog}=    Make Synthetic Catalog
    ${grid}=    Run Photo Zs    ${catalog}    refineZPhot=False
    ${refined}=    Run Photo Zs    ${catalog}
    Set Suite Variable    ${CATALOG}    ${catalog}
    Set Suite Variable    ${GRID}    ${grid}
    Set Suite Variable    ${REFINED}    ${refined}
