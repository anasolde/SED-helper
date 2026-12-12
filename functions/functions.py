import pandas as pd
import numpy as np
import os
import shutil
import zipfile
import tempfile
import sys
from pathlib import Path
import scipy.stats as sc

from astropy import units as u
from astropy.table import Table
from astropy.io import fits

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.backends.backend_pdf import PdfPages


# Sedfitter module: https://zenodo.org/records/10522816
import sedfitter_main.sedfitter as sd
from sedfitter_main.sedfitter.sed import SEDCube
from sedfitter_main.sedfitter.extinction import Extinction
import sedfitter_main.sedfitter.utils.io as io



def filter_aboveMS(listInstruments, directories, tempe_lim, outDir):

    '''Filter and select only the templates above MS and with valid values of Teff (above user limit)

       listInstruments (list[str]): Instruments used
       directories (list[str]): Directories with grid templates
       tempe_lim (float): Lower limit temperature
       outDir (str): Name of the directory where save new filter templates

       '''

    fichInfo='info.fits'
    fichStellar='stellar.fits'
    fichParameters='parameters.fits'
    fichFlux='flux.fits'
    fichCopiar= 'models.conf'
    
    
    #if needed, create a directory to save the files with only sources above the MS 
    if not os.path.exists(outDir):
        os.makedirs(outDir, exist_ok=True)
    
    for directory in directories:
        if not os.path.isdir(directory):
            continue
        pathInfo=os.path.join(directory, fichInfo)
        with fits.open(pathInfo) as hdul:
            metaMS = hdul[0].header
            infoMS = hdul[1].data
            headerMS = hdul[1].header
        
        # Step 1: Above MS != 0
        MSStars=infoMS[infoMS['Above MS']!=0]
        print("File info.fits:", infoMS)
        print("--------------------------------------------------"  )
        print(fichInfo)
        print(pathInfo)
    
    
        # Step 2: Teff model > 2000
        pathParams=os.path.join(directory, fichParameters)
        with fits.open(pathParams) as hdu_par:
            headerPars=hdu_par[0].header
            model_namesPar = hdu_par[1].data
            headerModelsPar=hdu_par[1].header
    
        cTempe=(model_namesPar['star.temperature']>=tempe_lim)
        modsTempe=model_namesPar['MODEL_NAME'][cTempe]
    
    
        filtered_models=[nmod for nmod in MSStars['Model Name'] if (nmod in modsTempe)]
        nModSelel=len(filtered_models)
    
        print("Stars above MS and with Teff > 2000: "+str(tempe_lim)+': ', nModSelel)
        
    
        #write the MSStars to a fits file
        outDirMod=os.path.join(outDir, directory)
        os.makedirs(outDirMod, exist_ok=True)
        pathMSOut=os.path.join(outDirMod, fichInfo)
            # Primary HDU (for metadata)
        hduMS = fits.PrimaryHDU()
        hduMS.header = metaMS
        hduMS.header['NMODELS'] = nModSelel
    
        # Convolved fluxes
        idx = np.isin(MSStars['Model Name'], filtered_models)
        msSelected=MSStars[idx]
        hdu1 = fits.BinTableHDU(msSelected, name='INFO')
        hdu1.data = msSelected
        hdu1.header = headerMS
        hdu1.header['NMODELS'] = nModSelel
    
        hdulist = fits.HDUList([hduMS, hdu1])
        hdulist.writeto(pathMSOut)
        print(f"Convolved file saved: {pathMSOut}")
    
        # Save parameters file
        idx = np.isin(model_namesPar['MODEL_NAME'], filtered_models)
        modSelected=model_namesPar[idx]
        hdu0 = fits.PrimaryHDU(header=headerPars)
        hdu1 = fits.BinTableHDU(modSelected, name='MODEL_NAME', header=headerModelsPar)
        
        hdu0.header['NMODELS'] = nModSelel
        hdu1.header['NAXIS2'] = nModSelel
        
        pathParOut = os.path.join(outDirMod, fichParameters)
        fits.HDUList([hdu0, hdu1]).writeto(pathParOut, overwrite=True)
        print(f" Parameters file saved: {pathParOut}")
    
    
        # Stellar
        pathStellar=os.path.join(directory, fichStellar)
        with fits.open(pathStellar) as hdu_st:
            prim = hdu_st[0].data
            headPrim= hdu_st[0].header
            model_names = hdu_st[1].data
            headModels= hdu_st[1].header
            specINFO = hdu_st[2].data
            headSpec= hdu_st[2].header
            vals = hdu_st[3].data
            headVals= hdu_st[3].header
        idx=np.isin(model_names['MODEL_NAME'], filtered_models)
        primAboveMS=prim[idx]
        modelsAboveMS=model_names[idx]
        valsAboveMS=vals[idx]
        hdu0 = fits.PrimaryHDU(primAboveMS,header=headPrim)
        hdu1 = fits.BinTableHDU(modelsAboveMS, name='MODEL_NAMES', header=headModels)
        hdu2 = fits.BinTableHDU(specINFO, name='SPECTRAL_INFO', header=headSpec)
        hdu3 = fits.ImageHDU(valsAboveMS, name='VALUES', header=headVals)
        nModSel=len(filtered_models)
        hdu0.header['NAXIS1'] = nModSelel
        hdu0.header['NMODELS'] = nModSelel
        hdu1.header['NAXIS2'] = nModSelel
        hdu3.header['NAXIS3'] = nModSelel
    
        pathStOut=os.path.join(outDirMod, fichStellar)
        fits.HDUList([hdu0, hdu1, hdu2, hdu3]).writeto(pathStOut, overwrite=True)
        print(f" Stellar file saved: {pathStOut}")
    
        # Flux
        pathFlux=os.path.join(directory, fichFlux)
        with fits.open(pathFlux) as hdu_fx:
            prim= hdu_fx[0].data
            headPrim= hdu_fx[0].header
            model_names = hdu_fx[1].data
            headModels= hdu_fx[1].header
            specINFO = hdu_fx[2].data
            headSpec= hdu_fx[2].header
            apertures = hdu_fx[3].data
            headApert= hdu_fx[3].header
            vals1 = hdu_fx[4].data
            headVals= hdu_fx[4].header
            uncert = hdu_fx[5].data
            headUncert= hdu_fx[5].header
    
        idx = np.isin(model_names['MODEL_NAME'], filtered_models)
        primSelected=prim[idx]
        modSelected=model_names[idx]
        valsSelected=vals1[idx]
        uncertSelected=uncert[idx]
        hdu0 = fits.PrimaryHDU(primSelected,header=headPrim)
        hdu1 = fits.BinTableHDU(modSelected, name='MODEL_NAMES', header=headModels)
        hdu2 = fits.BinTableHDU(specINFO, name='SPECTRAL_INFO', header=headSpec)
        hdu3 = fits.BinTableHDU(apertures, name='APERTURES', header=headApert)
        hdu4 = fits.ImageHDU(valsSelected, name='VALUES', header=headVals)
        hdu5 = fits.ImageHDU(uncertSelected, name='UNCERTAINTIES', header=headUncert)
        
        hdu0.header['NMODELS'] = nModSelel
        hdu0.header['NAXIS1'] = nModSelel
        hdu1.header['NAXIS2'] = nModSelel
        hdu4.header['NAXIS3'] = nModSelel
        hdu5.header['NAXIS3'] = nModSelel
    
        pathFluxOut = os.path.join(outDirMod, fichFlux)
        fits.HDUList([hdu0, hdu1, hdu2, hdu3, hdu4, hdu5]).writeto(pathFluxOut, overwrite=True)
        print(f" Flux file saved: {pathFluxOut}")
       
        
        # Copy .conf file
        pathFichCopiar=os.path.join(directory,fichCopiar)
        if os.path.exists(pathFichCopiar):
            pathFichDestino=os.path.join(outDirMod, fichCopiar)
            if not os.path.exists(pathFichDestino):
                shutil.copy(pathFichCopiar, pathFichDestino)
                print(f" Conf file copied: {pathFichDestino}")
            else:
                print(f"Conf file already exists: {pathFichDestino}")
        else:
            print(f"Conf file doesn't exist: {pathFichCopiar}")
    
        pathDirConvo=os.path.join(directory, 'convolved')
        if not listInstruments:
            listInstruments=os.listdir(pathDirConvo)
        for instrumento in listInstruments:
            pathInst=os.path.join(pathDirConvo, instrumento)
            pathInstOut=os.path.join(outDirMod, 'convolved', instrumento)
            os.makedirs(pathInstOut, exist_ok=False)
            if not os.path.isdir(pathInst):
                continue
            for archivo in os.listdir(pathInst):
                if not archivo.endswith('.fits'):
                    continue
                pathArchivo=os.path.join(pathInst, archivo)
                with fits.open(pathArchivo) as hdul:
                    metaData = hdul[0].header
                    infoFilts = hdul[1].data
                    headerFilts = hdul[1].header
                    infoApert = hdul[2].data
                    headerApert = hdul[2].header
                #select only the filters of models above the MS
                filtrosAboveMS=infoFilts[np.isin(infoFilts['MODEL_NAME'], filtered_models)]
                    # Primary HDU (for metadata)
                hduFilts = fits.PrimaryHDU()
                hduFilts.header = metaData
                hduFilts.header['NMODELS'] = nModSelel
                hdu1 = fits.BinTableHDU(filtrosAboveMS, name='FLUXES')
                hdu1.data = filtrosAboveMS
                hdu1.header = headerFilts
                hdu1.header['NAXIS2']= nModSelel
                hdu2 = fits.BinTableHDU(infoApert, name='APERTURES')
                hdu2.data = infoApert
                hdu2.header = headerApert
                hdulist = fits.HDUList([hduFilts, hdu1, hdu2])
                pathFiltOut=os.path.join(pathInstOut, archivo)
                hdulist.writeto(pathFiltOut)
                print(f"Filter file saved: {pathFiltOut}")
    
       
       
def change_grid(original_zip, outDir, directories):
    
    '''Compress the original model grids, delete the original folders,
       and copy the new family model grids to the current directory.

       original_zip (str): Name of the zip where original Richardson grids will be
       outDir (str): Name of the folder where new grids have been saved in filter_aboveMS
       directories (list[str]): Family models.
    '''
    original_zip = Path(original_zip)
    outDir = Path(outDir)

    with zipfile.ZipFile(original_zip, "w", zipfile.ZIP_DEFLATED) as zipf:
        for fam in directories:
            for file in Path(fam).rglob('*'):       
                if file.is_file():
                    zipf.write(file, file.relative_to('.'))
            print(f'{fam}  zipped.')

        for fam in directories:
            fam = Path(fam)
            shutil.rmtree(fam)
            print(f'{fam}  deleted.')

    for new_fam in outDir.iterdir():                 
        if new_fam.is_dir():
            shutil.copytree(str(new_fam), new_fam.name)
        print(new_fam, ' moved to directory.')

    shutil.rmtree(outDir)




def KL(fin):

    ''' Koenig & Leisawitz (2014) colour-colour / colour-magnitude diagrams with 2MASS and WISE filters

        fin [str]: Name of the csv file with the magnitudes 
    '''

    data= pd.read_csv(fin)

    test= data # auxiliar dataframe
    test['KL']= 'False'

    
    # Step 1: contaminants

    test_SFG = (
            (test['W2mag'] - test['W3mag'] > 2.3) & 
            (test['W1mag'] - test['W2mag'] < 1.0) & 
            (test['W1mag'] - test['W2mag'] < ((0.46 * (test['W2mag'] -test['W3mag'])) - 0.78)) &
            (test['W1mag'] > 13)
    )
    
    SFG_idx= test.index[test_SFG]
    test= test[~test_SFG]

    test_AGN =(
    (test['W1mag'] > ((1.8 * (test['W1mag'] - test['W3mag'])) + 4.1)) & 
    (test['W1mag'] > 13)| 
    (test['W1mag'] > test['W1mag'] - test['W3mag'] + 11.0)
)


    test_YSO_AGN =(
       (test['W4mag'] < 5.0) &
        ((test['W2mag'] - test['W4mag'] > 4.5) & ((test['W2mag'] - test['W4mag']) < 8.0 )) &
        (test['W1mag'] - test['W2mag'] > 1.0 ) &
        (test['W3mag'] - test['W4mag'] > 2.0 )
    ) 
    
    AGN= test[test_AGN & ~test_YSO_AGN]
    AGN_idx= AGN.index
    test= test[~(test_AGN & ~test_YSO_AGN)]


    
    # Step 2: YSOs

    YSO_classI = (
        (test['W2mag'] - test['W3mag'] > 2.0 ) &
        (test['W2mag'] - test['W3mag'] < 4.5 ) &
        (test['W1mag'] - test['W2mag'] > 0.46 * (test['W2mag'] - test['W3mag']) - 0.9) &
        (test['W1mag'] - test['W2mag'] > -0.42 * (test['W2mag'] - test['W3mag']) + 2.2)
    )

    
    YSO_classII = (
        (test['W1mag'] - test['W2mag'] > 0.25) &
        (test['W1mag'] - test['W2mag'] < 0.9 * (test['W2mag'] - test['W3mag']) - 0.25) &
        (test['W1mag'] - test['W2mag'] > -1.5 * (test['W2mag'] - test['W3mag']) + 2.1) &
        (test['W1mag'] - test['W2mag'] > 0.46 * (test['W2mag'] - test['W3mag']) - 0.9) &
        (test['W2mag'] - test['W3mag'] < 4.5 )
    )
    
    
    YSO_2MASS = (
        (test['Hmag'] - test['Kmag'] > 0.0) &
        (test['Hmag'] - test['Kmag'] > -1.76 * (test['W1mag'] - test['W2mag']) + 0.9) &
        (test['Hmag'] - test['Kmag'] < (0.55 / 0.16) * (test['W1mag'] - test['W2mag']) - 0.85) &
        (test['W1mag'] <= 13.0)
    ) 
    
    YSO_trDisk = (
         (test['W3mag'] - test['W4mag'] > 1.5) &
         (((test['W1mag'] - test['W2mag']) > 0.15) & ((test['W1mag'] - test['W2mag']) < 0.80 )) & 
         (test['W1mag'] - test['W2mag'] > 0.46 * (test['W2mag'] - test['W3mag']) - 0.9 ) &
         (test['W1mag'] <= 13.0 )
    )
    
    
    YSO= YSO_classI | YSO_classII | YSO_2MASS | YSO_trDisk  
    test_yso= test[YSO]


    # Step 3: From YSOs drop AGBs

    test_AGB = (
        ((test_yso['W1mag'] < (-10.0/3.0) * (test_yso['W1mag'] - test_yso['W2mag']) + 9.0) |
        (test_yso['W1mag'] < (6.0/7.0) * (test_yso['W1mag'] - test_yso['W2mag']) + 5.5)) |
        ((test_yso['W3mag'] - test_yso['W4mag'] < 1.9) &
        (test_yso['W1mag'] - test_yso['W2mag'] < test_yso['W3mag'] - test_yso['W4mag'] - 0.45))
    )

    AGB_idx= test_yso.index[test_AGB]

    data.loc[test.index[YSO_trDisk], 'KL'] = 'trDisk'
    data.loc[test.index[YSO_2MASS], 'KL'] = 'Class II'
    data.loc[test.index[YSO_classII], 'KL'] = 'Class II'
    data.loc[test.index[YSO_classI], 'KL'] = 'Class I'
    
    data.loc[SFG_idx, 'KL']= 'cont'
    data.loc[AGN_idx, 'KL']= 'cont'
    data.loc[AGB_idx, 'KL']= 'cont'

    data.to_csv(fin, index=False)
    




def final_diag(fin):
    
    ''' New colour-colour diagram defined in the source paper to classify the objects by 
        their photometric magnitudes 

        fin [str]: Name of the csv file with the magnitudes 
    '''

    blind= pd.read_csv(fin)

    sup_yso= blind[(blind['BPmag']-blind['RPmag'] > 0.75) & (blind['W1mag']-blind['W2mag'] > 0)]
    sup_cool= blind[(blind['BPmag']-blind['RPmag'] > 0.75) & (blind['W1mag']-blind['W2mag'] <= 0)]
    sup_ms= blind[(blind['BPmag']-blind['RPmag'] < 0.75) & (blind['W1mag']-blind['W2mag'] <= 0)]


    blind.loc[list(sup_yso.index), 'Clase_diag'] = 'YSO'
    blind.loc[list(sup_cool.index), 'Clase_diag'] = 'Cool'
    blind.loc[list(sup_ms.index), 'Clase_diag'] = 'MS'

    blind.to_csv(fin, index=False)

    with PdfPages('../examples/CMD.pdf') as pdf:       # CMD= colour-magnitude diagrams
    
        fig, ax = plt.subplots(1,1, figsize = (6,4.5)) 
        
        ax.scatter(blind['BPmag']-blind['RPmag'], blind['W1mag']-blind['W2mag'], color= 'k', marker='x', s=20)
        
        ax.xaxis.set_minor_locator(MultipleLocator(0.25))
        ax.yaxis.set_minor_locator(MultipleLocator(0.1))
        ax.grid(which='both', alpha=.25)
        
        ax.set_xlabel('BP-RP')      
        ax.set_ylabel('W1-W2')       
        
        xmin, xmax= -0.7, 4.
        ymin, ymax= -0.38, 1.11
        
        ax.fill_between([0.75, xmax], ymin, 0, color='red', alpha=0.15)
        ax.fill_between([xmin, 0.75], ymin, 0, color='gray', alpha=0.15)
        ax.fill_between([0.75, xmax], 0, ymax, color='blue', alpha=0.15)
        
        ax.axvline(x=0.75, color='gray', linestyle='--')
        ax.axhline(y=0, color='gray', linestyle='--')
        
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        
        plt.tight_layout()
        plt.show()
        pdf.savefig(fig)
        plt.close(fig)


        fig, ax = plt.subplots(1,1, figsize = (6,4.5)) 
        
        ax.scatter(sup_yso['BPmag']-sup_yso['RPmag'], sup_yso['W1mag']-sup_yso['W2mag'], color= 'b', marker='x', s=20)
        ax.scatter(sup_cool['BPmag']-sup_cool['RPmag'], sup_cool['W1mag']-sup_cool['W2mag'], color= 'r', marker='x', s=20)
        ax.scatter(sup_ms['BPmag']-sup_ms['RPmag'], sup_ms['W1mag']-sup_ms['W2mag'], color= 'k', marker='x', s=20)
        
        ax.xaxis.set_minor_locator(MultipleLocator(0.25))
        ax.yaxis.set_minor_locator(MultipleLocator(0.1))
        ax.grid(which='both', alpha=.25)
        
        ax.set_xlabel('BP-RP')      
        ax.set_ylabel('W1-W2')       
        
        xmin, xmax= -0.7, 4.
        ymin, ymax= -0.38, 1.11
        
        ax.fill_between([0.75, xmax], ymin, 0, color='red', alpha=0.15)
        ax.fill_between([xmin, 0.75], ymin, 0, color='gray', alpha=0.15)
        ax.fill_between([0.75, xmax], 0, ymax, color='blue', alpha=0.15)
        
        ax.axvline(x=0.75, color='gray', linestyle='--')
        ax.axhline(y=0, color='gray', linestyle='--')
        
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        
        plt.tight_layout()
        plt.show()
        pdf.savefig(fig)
        plt.close(fig)






def input_sedfitter(fin, fout, RA, DE, bands, zero_points, confidence):     #fin

    """Given input file, keys of RA and DEC in dataframe, bands to use in the fit, 
       zeropoints of these bands and confidence of measurements without error, 
       the function creates output txt file to use as input in Sedfitter algorithm.

       fin (str): name of the csv with data
       fout (str): name of the input file in the algorithm
       RA, DE (str): keys of RA, DEC coordinates in csv
       bands (list[str]): name of filters in mag
       zero_points (array): zero points of the bands in mJy in same order as bands
                https://svo2.cab.inta-csic.es/theory/fps3/
       confidence (float): confidence in measures without available error [0,1]
       
      """

    df = pd.read_csv(fin)
    
    souces_names= []
    for i in range(1,df.shape[0]+1):
        souces_names.append('src'+str(i))
    
    df['Name']= souces_names
    
    coord= []
    coord.append(RA)
    coord.append(DE)
    
    zeros= {}

    if len(bands) == len(zero_points):

        for i in range(len(bands)):
            zeros[bands[i]]= zero_points[i]

    else:
        sys.exit('Number of bands does not correspond to number of zeropoints')
        
        
    
    flags, fluxes = [],[]
    
    for b in bands:
        mag = f'{b}mag'
        emag = f'e_{b}mag'
        flag = f'flag{b}'

               
        df[flag]= len(df)*['0']
        df[flag] = np.where(df[mag].isna(),0,np.where(df[emag].isna(),3,1))

        zero= zeros[b]
        flux= zero*10**(-0.4*df[mag])
        error= flux*df[emag]*np.log(10)/2.5
        
        df[b]= flux
        df['e_'+b]= error
    
        flags.append(flag)
        fluxes.extend([b, 'e_'+b])
    
    df_flux= df[['Name'] + coord + flags + fluxes]
    
    
    
    for b in bands:
        f = f'{b}'
        ef = f'e_{b}'
        flag = f'flag{b}'

        
    
        if ef in df_flux.columns and flag in df_flux.columns:
            mask = (df_flux[flag] == 3) & (df_flux[ef].isna())
            df_flux.loc[mask, ef] = confidence                           
            
    
    df_flux = df_flux.fillna(0.0)   # Substitute NaN values with 0.0
    df_flux.to_csv(fout, sep=' ', index=False, header=False)





def best_fit (fin, folder_out, name_df, fileout_name, num_out, source_name):               

    '''Create csv file with source parameters based on the model selection criterion chosen
       
       fin (str): name of the csv with data (sample)
       folder_out (str): path of the output directory

       name_df (str): to select among K9, F3, BIC or any other criterium created by user
       fileout_name (str): path of the new file
       num_out (int): Number of models of the output fit 
       source_name (str): Prefix of the source 
    '''

    data= pd.read_csv(fin)
    N_sample= data.shape[0]

    names= []
    for i in range(1,N_sample+1):
        names.append(source_name+str(i))


    Chi= pd.read_csv(folder_out+'df_Chi.csv')
    col= np.array(Chi.columns)               
    families= np.array(Chi['Unnamed: 0'])

    BIC= pd.read_csv(folder_out+'BIC.csv')
    BIC= BIC[col[1:]]
    BIC.index=families
     
    K9= pd.read_csv(folder_out+'K9.csv')    
    K9= K9[col[1:]]
    K9.index=families

    F3= pd.read_csv(folder_out+'F3.csv')
    F3= F3[col[1:]]
    F3.index=families
    
    models= pd.read_csv(folder_out+'Models.csv')
    models= models[col[1:]]
    models.index=families

    param_model= pd.DataFrame(index=col[1:])
    param_model['Source']= names
    param_model['RAJ2000']= data['RAJ2000'].values
    param_model['DEJ2000']= data['DEJ2000'].values
    

    

    dataframes= {
        'K9': [False, K9],
        'F3': [False, F3],
        'BIC': [True, BIC],
        'Chi': [True, Chi]
    }

    order= dataframes[name_df][0]
    df= dataframes[name_df][1]


    fams_avail=[]
    for j in col[1:]:
        notnas= df[str(j)].notna()
        fams_avail.append(df[str(j)][notnas].sort_values(ascending=order).index.values)
        
      
    
    best_model=[]           # Model for each source
    family_model=[]         # Family of the best model
    best_stage=[]            # Stage of the best model
    best_class=[]            # Class of the best model



    
    Teff, Av, Scale, Alpha = [],[],[],[]
    best_Chi = []
    
    for i in range(N_sample) :        
        source = fams_avail[i]
        best_fam= source[0]
                                                     
    
        best_model.append(models[source_name+str(i+1)][str(best_fam)])
        family_model.append(best_fam)
    
        hdu_info= fits.open(best_fam+'/info.fits')
        t2= Table(hdu_info[1].data)
        selection2 = np.isin(t2['Model Name'], best_model)
        subtable2 = t2[selection2]
    
        best_stage.append(list(subtable2['Stage'])[0])
        best_class.append(list(subtable2['Class'])[0])
    
    
        # Parameters of sedfitter output
    
        file= folder_out+'result_'+best_fam+'/parameters_'+best_fam+'.csv'
        param_physics= pd.read_csv(file, engine='python')

        Teff.append(param_physics['Teff'][i])
        Av.append(param_physics['Av'][i])
        Scale.append(param_physics['Scale'][i])
        Alpha.append(param_physics['Alpha'][i])

            
        file_chi = folder_out+'result_'+best_fam+'/best'+best_fam+'.txt'
        
        with open(file_chi, "r", encoding="utf-8") as ms:
            lines = ms.readlines()
        
            indice = 2+ (num_out+1)*(i) +2
            
            line = lines[indice]
            elements = line.split()
            best_Chi.append(elements[2])     
              
    
    param_model['Family']= family_model
    param_model['Model']= best_model
    # param_model['Stage']= best_stage       Richardson, T. (2024) stage
    # param_model['Class']= best_class       Richardson, T. (2024) class
    param_model['Chi']= best_Chi

    

    # Geometry by families

    param_model.loc[param_model['Family'] == 's---s-i', 'Geometry'] = 'Bare'
    param_model.loc[param_model['Family'] == 'sp--s-i', 'Geometry'] = 'Disk'
    param_model.loc[param_model['Family'] == 'sp--h-i', 'Geometry'] = 'Disk'
    param_model.loc[param_model['Family'] == 's---smi', 'Geometry'] = 'Bare'
    param_model.loc[param_model['Family'] == 'sp--smi', 'Geometry'] = 'Disk'
    param_model.loc[param_model['Family'] == 'sp--hmi', 'Geometry'] = 'Disk'
    param_model.loc[param_model['Family'] == 's-p-smi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-p-hmi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-pbsmi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-pbhmi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-u-smi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-u-hmi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-ubsmi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 's-ubhmi', 'Geometry'] = 'Envelope'
    param_model.loc[param_model['Family'] == 'spu-smi', 'Geometry'] = 'Env + disk'
    param_model.loc[param_model['Family'] == 'spu-hmi', 'Geometry'] = 'Env + disk'
    param_model.loc[param_model['Family'] == 'spubsmi', 'Geometry'] = 'Env + disk'
    param_model.loc[param_model['Family'] == 'spubhmi', 'Geometry'] = 'Env + disk'
        

    
    param_model['Teff']= Teff
    param_model['Av']= Av
    param_model['Scale']= Scale        # related to distance --> scale = log10 (dist)
    param_model['Alpha']= Alpha        # spectral index


    

    param_model['Teff_gaia']= data['Teff'].values
    param_model['b_Teff_gaia']= data['b_Teff'].values
    param_model['B_Teff_gaia']= data['B_Teff'].values
    param_model['A0_gaia']= data['A0'].values
    param_model['b_A0_gaia']= data['b_A0'].values
    param_model['B_A0_gaia']= data['B_A0'].values
    param_model['rgeo_BJ']= data['rgeo'].values
    param_model['b_rgeo_BJ']= data['b_rgeo'].values
    param_model['B_rgeo_BJ']= data['B_rgeo'].values
    param_model['KL']= data['KL'].values

    

    param_model['SPT_fit'] = [get_sptype(t) for t in Teff]
    param_model['Class_fit'] = [get_class(a) for a in Alpha]

    param_model.to_csv(fileout_name, index=False)



    
    
def get_sptype(teff):
    '''Classify in MK spectral types by temperature'''

    skiff_ranges = {
        'O': (20000, 100000),
        'B': (10000, 20000),
        'A': (7500, 10000),
        'F': (6000, 7500),
        'G': (5200, 6000),
        'K': (3700, 5200),
        'M': (0, 3700)
    }
    
    for sp, (tmin, tmax) in skiff_ranges.items():
        if tmin <= teff < tmax:
            return sp
    return None



def get_class(alpha):
    '''Classify in evolutionary classes by spectral index'''

    class_ranges = {
        'Class I': (0.3, 100000),
        'Flat': (-0.3, 0.3),
        'Class II': (-1.6, -0.3),
        'Class III': (-2.5, -1.6),
        'b/MS': (-10000, -2.5)
    }
    
    for cl, (cl_min, cl_max) in class_ranges.items():
        if cl_min <= alpha < cl_max:
            return cl
    return None




def read_results(fin, folder_out, K_thres, F_thres, families, source_name):

    '''Read the output files with parameters and create K, F, BIC files with selected threshold
       
       fin (str): name of the csv with data
       folder_out (str): path of the output directory

       K_thres (int): threshold (multiplied by ndata) to use in K method
       F_thres (int): threshold (multiplied by ndata) to use in F method

       families (list[str]): families used in the fit
       source_name (str): Prefix of the source 
    '''

    
    data= pd.read_csv(fin)
    N_sample= data.shape[0]

    
    names= []
    for i in range(1,N_sample+1):
        names.append(source_name+str(i))


    #-----------------------------------------------------------------------------------------------------
    # Number of templates in each family (in this case, after filtering by above MS)
    num_eachmodel= [7552,67995,67545,7646,67866,67318,6762,6864,56554,59427,64594,65475,64490,64685,64475,65229,254704,513316]

    # if every template is used in the fit
    # num_eachmodel= [10000,90000,90000,10000,90000,90000,10000,10000,90000, 90000, 90000,90000,90000,90000,90000,90000,360000,720000]

    #----------------------------------------------------------------------------------------------------
    
    
    Nmodels= pd.DataFrame(np.tile(np.array(num_eachmodel).reshape(-1, 1), (1, N_sample)), index=families, columns= names)
    
    
    Nfit= []
    Ndat= []
    Chi2= []
    Models= []
    
    
    for fam in families:
        model_file= folder_out+'result_'+str(fam)+'/best'+str(fam)+'.txt'
        
        with open(model_file,'r') as models:
        
            for _ in range(3):             # Header
                next(models)
            
            table_model= []
            table_chi= []
            table_data= []
            table_fit=[]

            for j in range(N_sample):         # Fits every sources for a family
                cab= next(models).split()
                
                ndata= int(cab[1])
                nfits= int(cab[2])
                
                model_fit=[]
                chi_fit=[]
                
                for i in range(nfits):               # For each source
                    fit = next(models).split()
                    model_fit.append((fit[1]))
                    chi_fit.append(float(fit[2]))
                    
                table_model.append(model_fit[0])
                table_chi.append(chi_fit)
                table_data.append(ndata)
                table_fit.append(nfits)
    
            Chi2.append(table_chi)
            Models.append(table_model)
            Ndat.append(table_data)                   # Ndat and Nfit are unique for family and source
            Nfit.append(table_fit)
        
              
    
    all_nfit= pd.DataFrame(Nfit, columns=names, index=families)
    all_ndat= pd.DataFrame(Ndat, columns=names, index=families)
    all_chi= pd.DataFrame(Chi2, columns=names, index=families)
    all_models= pd.DataFrame(Models, columns=names, index=families)
    
    
    
    best_Chi= []
    
    for i in range(len(Chi2)):
        chi_source= []
        
        for j in range(len(Chi2[0])):
            chi=Chi2[i][j]
            chi_source.append(min(chi))
        best_Chi.append(chi_source)
    
    df_Chi= pd.DataFrame(best_Chi, columns=names, index=families)
    
    df_Chi.to_csv(folder_out+'df_Chi.csv', index=True)
    all_ndat.to_csv(folder_out+'Npoint.csv', index=True)
    all_models.to_csv(folder_out+'Models.csv', index=True)
    
    #########################################################################################

    # Method F
    # Fit chi2-chi2best < t·ndata 
    # choose chi2best for each family 
    
    Good_F3= pd.DataFrame(columns= all_chi.columns, index= all_chi.index)
    
    for i in names:
        column_f3=[]
        for j in families:
            column_f3.append(sum((all_chi[i][j] - df_Chi[i][j]) < F_thres*10))   # ndata= 10  
    
        Good_F3[i]= column_f3
            
    Good_F3.to_csv(folder_out+'Nfits_F3.csv', index= True)

    F3= pd.DataFrame(columns= all_chi.columns, index= all_chi.index)
    F3= Good_F3 / Nmodels
    F3.to_csv(folder_out+'F3.csv', index= True)


    #########################################################################################
    
    # Method K
    # Fit chi2-chi2total < t·ndata 
    # choose chi2total for each source (for each column)
    
    good=[]
    
    # First loop to get Chi2total
    
    for j in range(len(Chi2[0])):     
        best=[]                            # min of each cell
        for i in range(len(Chi2)):      
            list_chi= Chi2[i][j]
            best.append(list_chi[0])
        total= min(best)
    
    # Second loop to get Nfits
    
        fit=[]
        for i in range(len(Chi2)):
            list_chi= Chi2[i][j]
            criteria=[]
            for k in list_chi:
                criteria.append(k-total < K_thres*10)         # different criteria
            fit.append(sum(criteria))
        good.append(fit)
    
    Good_models= pd.DataFrame(good, index=names, columns=families).transpose()
    Good_models.to_csv(folder_out+'Good_K9.csv', index=True)
    
    Nfits_rel= Good_models / Nmodels
    Nfits_K9= pd.DataFrame()
    
    for i in names:
        Nfits_K9[str(i)]= Nfits_rel[str(i)] / np.mean(Nfits_rel[str(i)])
    
    Nfits_K9.to_csv(folder_out+'K9.csv', index=True)



     ########################################################################################
    
    # Bayesian criterium 
    
    # AIC= -2*np.log(likelihood) + 2*n_par
    # BIC= -2*np.log(likelihood) + n_par*np.log(Ndata)
    
    
    # n_par=[]
    for fam in families:
        model_file= folder_out+'result_'+str(fam)+'/best'+str(fam)+'.txt'
        with open(model_file,'r') as file:
            lines = file.readlines()
            # n_par.append(len(lines[4].split())-5)    

    n_par= [4,10,11,4,10,11,6,7,10,11,7,8,10,11,11,12,14,15]
    
    BIC= []
    
    for i in range(len(Chi2)):
        bic_source= []
    
        for j in range(len(Chi2[0])):
            bic= best_Chi[i][j] + n_par[i]*np.log(Ndat[i][j])         # -2*np.log(likelihood) = Chi         
            bic_source.append(bic)
        BIC.append(bic_source)
    
    df_BIC= pd.DataFrame(BIC, columns=names, index=families)
     
    df_BIC.to_csv(folder_out+'BIC.csv', index=True)

#------------------------------------------------------------------------------------------------------



    # Create parameters file in folder_out
       
    
    names= []
    for i in range(1,data.shape[0]+1):
        names.append('src'+str(i))



    for fam in families:
        model_file= folder_out+'result_'+str(fam)+'/best'+str(fam)+'.txt'
    
        Av=[]
        Scale=[]
        Teff=[]
        Alpha=[]
        
        with open(model_file,'r') as models:
                
            for _ in range(3):             # Header
                next(models)
            
            for j in range(N_sample):             
                cab= next(models).split()
                
                ndata= int(cab[1])
                nfits= int(cab[2])  
                
                fit = next(models).split()
                Av.append(float(fit[3]))
                Scale.append(float(fit[4]))
                Teff.append(float(fit[6]))      
                Alpha.append(float(fit[-1]))
                
        
                for _ in range(nfits-1):
                    next(models)
    
        
        par_file= pd.DataFrame(index= names)
        par_file['Av']= Av
        par_file['Scale']= Scale
        par_file['Teff']= Teff
        par_file['Alpha']= Alpha
        par_file.to_csv(folder_out+'result_'+str(fam)+'/parameters_'+str(fam)+'.csv')





def create_dir_safe(dir_name):
    os.makedirs(dir_name, exist_ok=True)    




def plot_sed(folder_out, fileout_name, good_models, source_name):

    '''Sedfitter plot sed routine: https://sedfitter.readthedocs.io/en/stable/api/sedfitter.plot.html#sedfitter.plot

       folder_out (str): path of the directory with the outputs
       fileout_name (str): path of the output file where the results are
       good_models (str): path of the csv file with number of good models (from reading routine)
       source_name (str): Prefix of the source

       '''

    io.create_dir = create_dir_safe     # avoid sedfitter rewrite folder
    
    result_file= pd.read_csv(fileout_name)
    result_good= pd.read_csv(good_models)
    result_good.set_index('Unnamed: 0', inplace=True)
   
    
    N= result_file.shape[0]
    fams_ok= list(result_file.Family)
    
    
    for source in range(N):
        families= []
        family= fams_ok[source]
        families.append(family)
    
        
        Ngood= result_good.loc[family, source_name+str(source+1)]
        out_format= ('N', Ngood)  
    
        dst= folder_out+'fitinfo'
    
        file_output = dst+'/temp_file'+str(source)+'_'+family+'_out.fitinfo'
    
        sd.plot(file_output,
                output_dir=folder_out+'plots',
                format='pdf',
                plot_mode='A',
                select_format=('N', Ngood),                 #default= ('N',1)
                show_convolved=True, show_sed=True,      
                x_mode='A',
                y_mode='A',)
    
    


def plot_one_source(folder_out,source, family, Ngood):

    ''' Plot a single fit 
    
        source (int): Number of the source (as in the fit)
        family (str): Family of the fit
        Ngood (int): Number of good models to plot along the best (if only the best is desired, Ngood=1)
        
        '''


    dst= folder_out+'fitinfo'
    
    file_output = dst+'/temp_file'+str(source-1)+'_'+family+'_out.fitinfo'
        
    sd.plot(file_output,
            output_dir=folder_out+'plots',
            format='pdf',
            plot_mode='A',
            select_format=('N', Ngood),                 #default= ('N',1)
            show_convolved=True, show_sed=True,      
            x_mode='A',
            y_mode='A',)
    


def fit_routine(fin, fout, folder_out, out_format, filters, families):

    '''Fit sedfitter routine: https://sedfitter.readthedocs.io/en/stable/api/sedfitter.fit.html#sedfitter.fit

       fin (str): name of the csv with data
       fout (str): name of the input file in the algorithm
       folder_out (str): path of the new output directory
       out_format (tuple): which fits should be output
       filters (list[str]): name of used bands as named in family folders
       families (list[str]): families to use in the fit
    '''

    data = pd.read_csv(fin)
    N= data.shape[0]
    extinction = Extinction.from_file('./sedfitter_main/examples/kmh94.par', columns=[0, 3],
                                                 wav_unit=u.micron, chi_unit=u.cm**2 / u.g)

    aps = np.full(len(filters), 3.0)  # Apertures for the filters: [0.5, 22] microns
    apertures = aps * u.arcsec

    with open(fout) as main:
        for source, line in enumerate(main):

            with tempfile.TemporaryDirectory(prefix="sedfit_") as tmpdir:
                tmpdir = Path(tmpdir)

                file_input = tmpdir / f"temp_source_{source}.txt"
                file_input.write_text(line)

                star = data.loc[source]

                # -------------------------------------------------------------------
                # Distance and extinction of each source

                distance = [star.b_rgeo/1000, star.B_rgeo/1000] * u.kpc  # geometric distance from Bailer-Jones
                av = [star.b_A0, star.B_A0]                       # extinction from Gaia GSP-Phot

                # -------------------------------------------------------------------

                for fam in families:
                    out_dir = tmpdir / f"result_{source+1}_{fam}"
                    out_dir.mkdir(exist_ok=True)

                    file_output = tmpdir / f"temp_file{source}_{fam}_out.fitinfo"

                    try:
                        sd.fit(str(file_input), filters, apertures, fam, str(file_output),
                               extinction_law=extinction, distance_range=distance, av_range=av,
                               output_format=out_format, output_convolved=True, remove_resolved=True)

                        sd.write_parameters(str(file_output), str(out_dir / f"best{fam}.txt"),
                                            select_format=out_format)

                        os.makedirs(folder_out+"/fitinfo", exist_ok=True)
                        shutil.copy2(file_output, Path(folder_out+"/fitinfo") / file_output.name)

                    except Exception as e:
                        print(f"Error source {source+1} in family {fam}")
                        print(e)

                # -------------------------------------------------------------------
                # Copy final parameter folders outside the temporary directory

                for fam in families:
                    orgn = tmpdir / f"result_{source+1}_{fam}"
                    dst = Path(f"result{source+1}_{fam}")

                    if dst.exists():
                        shutil.rmtree(dst)
                    shutil.copytree(orgn, dst)

                # At the end of this iteration, the temporary directory is deleted

    #--------------------------------------------------------------------------------------------------------
    
    # Join by families and remove temporary files and directories created in the fit
    
    for fam in families: 
        os.makedirs(folder_out+'result_'+str(fam), exist_ok=True) 
        fam_param= folder_out+'result_'+str(fam)+'/best'+str(fam)+'.txt' 

        with open(fam_param, 'a') as fout: 
            for source in range(N): 
                path= 'result'+str(source+1)+'_'+str(fam)+'/best'+str(fam)+'.txt' 
            
                with open(path,'r') as fin: 
                    if source==0: 
                        line = fin.readline() 
                    
                        while line: 
                            fout.write(line) 
                            line = fin.readline() 
                    else: 
                        for _ in range(3): # header 
                            fin.readline() 
                        line = fin.readline() 
                        
                        while line: 
                            fout.write(line) 
                            line = fin.readline() 
                            
        # remove temporary directories 
                            
        for source in range(N): 
            path= 'result'+str(source+1)+'_'+str(fam) 
            shutil.rmtree(path)
                    
                

   

