from setuptools import setup

setup(
    name="ek80-psd",
    version="0.1.0",
    description="Extract complex samples from Simrad EK80 .raw files and "
                "compute/plot a Welch power spectral density per channel",
    py_modules=["ek80_psd", "ek80_scan"],
    python_requires=">=3.9",
    install_requires=[
        "echopype",
        "numpy",
        "scipy",
        "matplotlib",
    ],
    entry_points={
        "console_scripts": [
            "ek80-psd=ek80_psd:main",
            "ek80-scan=ek80_scan:main",
        ],
    },
    classifiers=[
        "Programming Language :: Python :: 3",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering",
    ],
)
