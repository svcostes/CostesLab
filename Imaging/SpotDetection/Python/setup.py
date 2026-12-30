from setuptools import setup, find_packages

setup(
    name='costeslab',
    version='0.1.0',
    author='Sylvain Costes',
    description='Costes Lab image analysis library',
    packages=find_packages(),
    install_requires=[
        'diplib',
        'tifffile',
        'numpy',
        'scipy',
        'scikit-image',
        'scikit-learn',
        'cellpose',
        'plotly',
        'pandas',
        'matplotlib',
        'tqdm',
        'statsmodels',
        'czifile',
    ],
    python_requires='>=3.9',
)
