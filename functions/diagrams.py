import pandas as pd
import numpy as np

from matplotlib.ticker import MultipleLocator
from matplotlib.backends.backend_pdf import PdfPages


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
    test= test[~AGN]


    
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


    test.loc[YSO_trDisk, 'KL'] = 'trDisk'
    test.loc[YSO_2MASS, 'KL'] = 'Class II'
    test.loc[YSO_claseII, 'KL'] = 'Class II'
    test.loc[YSO_claseI, 'KL'] = 'Class I'
    
    test.loc[test_SFG, 'KL']= 'cont'
    test.loc[AGN, 'KL']= 'cont'
    test.loc[test_AGB, 'KL']= 'cont'

    data['KL']= test.KL
    data.to_csv(fin, index=False)
    




def final_diag(fin):
    
    ''' New colour-colour diagram defined in the source paper to classify the objects by 
        their photometric magnitudes 

        fin [str]: Name of the csv file with the magnitudes 
        plot [str]: Name of the pdf file where the diagram plot will be saved.
    '''

    data= pd.read_csv(fin)

    sup_yso= blind[(blind['BPmag']-blind['RPmag'] > 0.75) & (blind['W1mag']-blind['W2mag'] > 0)]
    sup_cool= blind[(blind['BPmag']-blind['RPmag'] > 0.75) & (blind['W1mag']-blind['W2mag'] <= 0)]
    sup_ms= blind[(blind['BPmag']-blind['RPmag'] < 0.75) & (blind['W1mag']-blind['W2mag'] <= 0)]


    blind.loc[list(sup_yso.index), 'Clase_diag'] = 'YSO'
    blind.loc[list(sup_cool.index), 'Clase_diag'] = 'Cool'
    blind.loc[list(sup_ms.index), 'Clase_diag'] = 'MS'

    os.makedirs('../examples/result', exist_ok=True)

    with PdfPages('../examples/result/plot_final.pdf') as pdf:
    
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
