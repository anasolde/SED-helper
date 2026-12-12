# Examples

## Usage of the notebooks

This folder contains a sample dataset of **15 objects** to run the complete method:

- **5 YSO objects** (0–4)
- **5 MS objects** (5–9)
- **5 Cool objects** (10–14)

After running the entire notebook, all outputs are written to the same folder:

- **sample.txt** the input for the fit algorithm
- **CMD.pdf** with the colour diagram described in the source paper
- **res_*method*.csv** the output with all the parameters of the objects and the ones provided by the fit. There are 3 of these, depending on the method: *K9*, *F3*, *BIC*

Along with this, an additional subfolder `out` will be created containing the outputs of the fit itself:

- **fitinfo** directory with the outputs of *sedfitter.fit* function
- **plots** directory with the plots of the best fit employed by the *K9* method
- Extra auxiliary files and directories with intermediate steps
  
---

## Reproduce the source paper results

The **3 different samples** used in the paper, along with their corresponding results, will be available on Zenodo *(in prep.)*.
