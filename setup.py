"""
Setup script for the Expanding Universe Simulation package.
"""

from setuptools import setup, find_packages

with open('README.md', 'r', encoding='utf-8') as f:
    long_description = f.read()

with open('requirements.txt', 'r', encoding='utf-8') as f:
    requirements = f.read().splitlines()

setup(
    name='expanding_universe',
    version='1.0.0',
    description='Numerical simulation of an expanding universe (Friedmann-Lemaître model)',
    long_description=long_description,
    long_description_content_type='text/markdown',
    author='VS Code Copilot',
    packages=find_packages(include=['src']),
    install_requires=requirements,
    python_requires='>=3.8',
    classifiers=[
        'Programming Language :: Python :: 3',
        'License :: OSI Approved :: MIT License',
        'Operating System :: OS Independent',
        'Intended Audience :: Science/Research',
        'Topic :: Scientific/Engineering :: Physics',
        'Topic :: Scientific/Engineering :: Astronomy',
    ],
)
