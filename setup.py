from setuptools import setup

setup(
    name="ekPSD",
    version="0.1.0",
    description="Extract complex samples from Simrad EK80 .raw files and "
                "compute/plot a Welch power spectral density per channel",
    author="Val E. Schmidt",
    license="BSD-3-Clause",
    long_description=open("README.md", encoding="utf-8").read(),
    long_description_content_type="text/markdown",
    py_modules=["ekPSD", "ekScan"],
    python_requires=">=3.9",
    install_requires=[
        "echopype",
        "numpy",
        "scipy",
        "matplotlib",
    ],
    entry_points={
        "console_scripts": [
            "ekPSD=ekPSD:main",
            "ekScan=ekScan:main",
        ],
    },
    classifiers=[
        "License :: OSI Approved :: BSD License",
        "Programming Language :: Python :: 3",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering",
    ],
)
