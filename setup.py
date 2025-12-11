# setup.py
from setuptools import setup, find_packages

setup(
    name="omics-diff",
    version="0.1.0",
    description="Lightweight side-by-side visual comparison for spatial omics (AnnData) datasets",
    packages=find_packages(),
    include_package_data=True,
    install_requires=[
        "dash>=2.0",
        "plotly>=5.0",
        "anndata>=0.8",
        "pandas",
        "numpy",
        # Image and scientific dependencies for image handling and AnnData I/O
        "pillow",
        # "pyvips",
        # "tifffile",
        # "openslide-python",
        # "scikit-image",
        "scipy",
        "h5py"
    ],
    entry_points={
        "console_scripts": [
            "omics-diff=omics_diff.cli:main"
        ]
    }
)