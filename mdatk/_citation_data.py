"""Reference and resource data for :mod:`mdatk.citations`.

Every reference records in ``verified`` where its details were checked: ``pdf:<file>`` (text of the
article itself), ``ref-list:<file>`` (the reference list of one of those articles), ``repo:<url>``
(the project's own README / CITATION file), ``github-bib:<url>`` (a third-party BibTeX file on
GitHub), ``web:<url>`` (the article's own page, e.g. its PubMed Central copy), ``crossref:<url>`` (the
DOI's Crossref record: the publisher's metadata) or ``memory``.  Page
numbers that could not be checked are left out rather than guessed.
"""

REFERENCE_DATA = [
    {
        "key": 'michaudagrawal2011',
        "text": (
            'Michaud-Agrawal N., Denning E. J., Woolf T. B., Beckstein O. J. Comput. Chem. 2011, 32, '
            '2319-2327. doi:10.1002/jcc.21787'
        ),
        "bibtex": (
            '@article{michaudagrawal2011,\n  author = {Michaud-Agrawal, N. and Denning, E. J. and Woolf, '
            'T. B. and Beckstein, O.},\n  title = {{MDAnalysis: A Toolkit for the Analysis of Molecular '
            'Dynamics Simulations}},\n  journal = {Journal of Computational Chemistry},\n  year = '
            '{2011},\n  volume = {32},\n  pages = {2319--2327},\n  doi = {10.1002/jcc.21787}\n}'
        ),
        "doi": '10.1002/jcc.21787',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/MDAnalysis/mdanalysis/develop/README.rst',
    },
    {
        "key": 'gowers2016',
        "text": (
            'Gowers R. J., Linke M., Barnoud J., Reddy T. J. E., Melo M. N., Seyler S. L., Domański J., '
            'Dotson D. L., Buchoux S., Kenney I. M., et al. In Proceedings of the 15th Python in Science '
            'Conference (SciPy 2016), S. Benthall and S. Rostrup, Eds.; Austin, TX, 2016. '
            'doi:10.25080/Majora-629e541a-00e'
        ),
        "bibtex": (
            '@inproceedings{gowers2016,\n  author = {Gowers, R. J. and Linke, M. and Barnoud, J. and '
            'Reddy, T. J. E. and Melo, M. N. and Seyler, S. L. and Domański, J. and Dotson, D. L. and '
            'Buchoux, S. and Kenney, I. M. and Beckstein, O.},\n  title = {{MDAnalysis: A Python Package '
            'for the Rapid Analysis of Molecular Dynamics Simulations}},\n  booktitle = {Proceedings of '
            'the 15th Python in Science Conference},\n  editor = {Benthall, S. and Rostrup, S.},\n  '
            'address = {Austin, TX},\n  year = {2016},\n  doi = {10.25080/Majora-629e541a-00e}\n}'
        ),
        "doi": '10.25080/Majora-629e541a-00e',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/MDAnalysis/mdanalysis/develop/README.rst',
    },
    {
        "key": 'harris2020',
        "text": (
            'Harris C. R., Millman K. J., van der Walt S. J., Gommers R., Virtanen P., Cournapeau D., '
            'Wieser E., Taylor J., Berg S., Smith N. J., et al. Nature 2020, 585, 357-362. '
            'doi:10.1038/s41586-020-2649-2'
        ),
        "bibtex": (
            '@article{harris2020,\n  author = {Harris, C. R. and Millman, K. J. and {van der Walt}, S. J. '
            'and Gommers, R. and Virtanen, P. and Cournapeau, D. and Wieser, E. and Taylor, J. and Berg, '
            'S. and Smith, N. J. and Kern, R. and Picus, M. and Hoyer, S. and {van Kerkwijk}, M. H. and '
            'Brett, M. and Haldane, A. and {Fernández del Río}, J. and Wiebe, M. and Peterson, P. and '
            'Gérard-Marchant, P. and Sheppard, K. and Reddy, T. and Weckesser, W. and Abbasi, H. and '
            'Gohlke, C. and Oliphant, T. E.},\n  title = {{Array programming with {NumPy}}},\n  journal = '
            '{Nature},\n  year = {2020},\n  volume = {585},\n  pages = {357--362},\n  doi = '
            '{10.1038/s41586-020-2649-2}\n}'
        ),
        "doi": '10.1038/s41586-020-2649-2',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/numpy/numpy/main/CITATION.bib',
    },
    {
        "key": 'virtanen2020',
        "text": (
            'Virtanen P., Gommers R., Oliphant T. E., Haberland M., Reddy T., Cournapeau D., Burovski E., '
            'Peterson P., Weckesser W., Bright J., et al. Nat. Methods 2020, 17, 261-272. '
            'doi:10.1038/s41592-019-0686-2'
        ),
        "bibtex": (
            '@article{virtanen2020,\n  author = {Virtanen, P. and Gommers, R. and Oliphant, T. E. and '
            'Haberland, M. and Reddy, T. and Cournapeau, D. and Burovski, E. and Peterson, P. and '
            'Weckesser, W. and Bright, J. and {van der Walt}, S. J. and Brett, M. and Wilson, J. and '
            'Millman, K. J. and Mayorov, N. and Nelson, A. R. J. and Jones, E. and Kern, R. and Larson, '
            'E. and Carey, C. J. and Polat, İ. and Feng, Y. and Moore, E. W. and VanderPlas, J. and '
            'Laxalde, D. and Perktold, J. and Cimrman, R. and Henriksen, I. and Quintero, E. A. and '
            'Harris, C. R. and Archibald, A. M. and Ribeiro, A. H. and Pedregosa, F. and {van Mulbregt}, '
            'P. and {SciPy 1.0 Contributors}},\n  title = {{{SciPy} 1.0: Fundamental Algorithms for '
            'Scientific Computing in {Python}}},\n  journal = {Nature Methods},\n  year = {2020},\n  '
            'volume = {17},\n  pages = {261--272},\n  doi = {10.1038/s41592-019-0686-2}\n}'
        ),
        "doi": '10.1038/s41592-019-0686-2',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/scipy/scipy/main/CITATION.bib',
    },
    {
        "key": 'hunter2007',
        "text": 'Hunter J. D. Comput. Sci. Eng. 2007, 9, 90-95. doi:10.1109/MCSE.2007.55',
        "bibtex": (
            '@article{hunter2007,\n  author = {Hunter, J. D.},\n  title = {{Matplotlib: A 2D Graphics '
            'Environment}},\n  journal = {Computing in Science \\& Engineering},\n  year = {2007},\n  '
            'volume = {9},\n  number = {3},\n  pages = {90--95},\n  doi = {10.1109/MCSE.2007.55}\n}'
        ),
        "doi": '10.1109/MCSE.2007.55',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/matplotlib/matplotlib/main/CITATION.cff',
    },
    {
        "key": 'roe2013',
        "text": (
            'Roe D. R., Cheatham T. E. J. Chem. Theory Comput. 2013, 9, 3084-3095. doi:10.1021/ct400341p'
        ),
        "bibtex": (
            '@article{roe2013,\n  author = {Roe, D. R. and Cheatham, III, T. E.},\n  title = {{{PTRAJ} '
            'and {CPPTRAJ}: Software for Processing and Analysis of Molecular Dynamics Trajectory '
            'Data}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = {2013},\n  '
            'volume = {9},\n  number = {7},\n  pages = {3084--3095},\n  doi = {10.1021/ct400341p}\n}'
        ),
        "doi": '10.1021/ct400341p',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/Amber-MD/cpptraj/master/README.md',
    },
    {
        "key": 'ffmpeg',
        "text": 'FFmpeg Developers. FFmpeg. https://ffmpeg.org',
        "bibtex": (
            '@software{ffmpeg,\n  author = {{FFmpeg Developers}},\n  title = {{FFmpeg}},\n  url = '
            '{https://ffmpeg.org}\n}'
        ),
        "doi": '',
        "url": 'https://ffmpeg.org',
        "verified": (
            'repo:https://raw.githubusercontent.com/FFmpeg/FFmpeg/master/README.md (no paper; project '
            'asks for none)'
        ),
    },
    {
        "key": 'schroeder2006',
        "text": (
            'Schroeder W., Martin K., Lorensen B. The Visualization Toolkit, 4th ed. Kitware, 2006. ISBN '
            '978-1-930934-19-1'
        ),
        "bibtex": (
            '@book{schroeder2006,\n  author = {Schroeder, W. and Martin, K. and Lorensen, B.},\n  title = '
            '{{The Visualization Toolkit}},\n  edition = {4th},\n  publisher = {Kitware},\n  year = '
            '{2006},\n  isbn = {978-1-930934-19-1}\n}'
        ),
        "doi": '',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/Kitware/VTK/master/Documentation/docs/about.md',
    },
    {
        "key": 'case2023',
        "text": (
            'Case D. A., Aktulga H. M., Belfon K., Cerutti D. S., Cisneros G. A., Cruzeiro V. W. D., '
            'Forouzesh N., Giese T. J., Götz A. W., Gohlke H., et al. J. Chem. Inf. Model. 2023, 63, '
            '6183-6191. doi:10.1021/acs.jcim.3c01153'
        ),
        "bibtex": (
            '@article{case2023,\n  author = {Case, D. A. and Aktulga, H. M. and Belfon, K. and Cerutti, '
            'D. S. and Cisneros, G. A. and Cruzeiro, V. W. D. and Forouzesh, N. and Giese, T. J. and '
            'Götz, A. W. and Gohlke, H. and Izadi, S. and Kasavajhala, K. and Kaymak, M. C. and King, E. '
            'and Kurtzman, T. and Lee, T.-S. and Li, P. and Liu, J. and Luchko, T. and Luo, R. and '
            "Manathunga, M. and Machado, M. R. and Nguyen, H. M. and O'Hearn, K. A. and Onufriev, A. V. "
            'and Pan, F. and Pantano, S. and Qi, R. and Rahnamoun, A. and Risheh, A. and Schott-Verdugo, '
            'S. and Shajan, A. and Swails, J. and Wang, J. and Wei, H. and Wu, X. and Wu, Y. and Zhang, '
            'S. and Zhao, S. and Zhu, Q. and Cheatham, III, T. E. and Roe, D. R. and Roitberg, A. and '
            'Simmerling, C. and York, D. M. and Nagan, M. C. and Merz, Jr., K. M.},\n  title = '
            '{{{AmberTools}}},\n  journal = {Journal of Chemical Information and Modeling},\n  year = '
            '{2023},\n  volume = {63},\n  number = {20},\n  pages = {6183--6191},\n  doi = '
            '{10.1021/acs.jcim.3c01153}\n}'
        ),
        "doi": '10.1021/acs.jcim.3c01153',
        "url": '',
        "verified": (
            'github-bib:https://github.com/matsunagalab/mdclaw/blob/main/mdclaw/evidence/references.bib'
        ),
    },
    {
        "key": 'shirts2017',
        "text": (
            'Shirts M. R., Klein C., Swails J. M., Yin J., Gilson M. K., Mobley D. L., Case D. A., Zhong '
            'E. D. J. Comput.-Aided Mol. Des. 2017, 31, 147-161. doi:10.1007/s10822-016-9977-1'
        ),
        "bibtex": (
            '@article{shirts2017,\n  author = {Shirts, M. R. and Klein, C. and Swails, J. M. and Yin, J. '
            'and Gilson, M. K. and Mobley, D. L. and Case, D. A. and Zhong, E. D.},\n  title = {{Lessons '
            'learned from comparing molecular dynamics engines on the {SAMPL5} dataset}},\n  journal = '
            '{Journal of Computer-Aided Molecular Design},\n  year = {2017},\n  volume = {31},\n  number '
            '= {1},\n  pages = {147--161},\n  doi = {10.1007/s10822-016-9977-1}\n}'
        ),
        "doi": '10.1007/s10822-016-9977-1',
        "url": '',
        "verified": (
            'repo:https://raw.githubusercontent.com/ParmEd/ParmEd/master/README.md (doi); '
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 55)'
        ),
    },
    {
        "key": 'salomonferrer2013',
        "text": (
            'Salomon-Ferrer R., Götz A. W., Poole D., Le Grand S., Walker R. C. J. Chem. Theory Comput. '
            '2013, 9, 3878-3888. doi:10.1021/ct400314y'
        ),
        "bibtex": (
            '@article{salomonferrer2013,\n  author = {Salomon-Ferrer, R. and Götz, A. W. and Poole, D. '
            'and {Le Grand}, S. and Walker, R. C.},\n  title = {{Routine Microsecond Molecular Dynamics '
            'Simulations with {AMBER} on {GPUs}. 2. Explicit Solvent Particle Mesh {Ewald}}},\n  journal '
            '= {Journal of Chemical Theory and Computation},\n  year = {2013},\n  volume = {9},\n  number '
            '= {9},\n  pages = {3878--3888},\n  doi = {10.1021/ct400314y}\n}'
        ),
        "doi": '10.1021/ct400314y',
        "url": '',
        "verified": (
            'github-bib:https://github.com/jrihon/thesis/blob/main/chapters/02_chapter/02_chapter.bib'
        ),
    },
    {
        "key": 'goetz2012',
        "text": (
            'Götz A. W., Williamson M. J., Xu D., Poole D., Le Grand S., Walker R. C. J. Chem. Theory '
            'Comput. 2012, 8, 1542-1555. doi:10.1021/ct200909j'
        ),
        "bibtex": (
            '@article{goetz2012,\n  author = {Götz, A. W. and Williamson, M. J. and Xu, D. and Poole, D. '
            'and {Le Grand}, S. and Walker, R. C.},\n  title = {{Routine Microsecond Molecular Dynamics '
            'Simulations with {AMBER} on {GPUs}. 1. Generalized {Born}}},\n  journal = {Journal of '
            'Chemical Theory and Computation},\n  year = {2012},\n  volume = {8},\n  pages = '
            '{1542--1555},\n  doi = {10.1021/ct200909j}\n}'
        ),
        "doi": '10.1021/ct200909j',
        "url": '',
        "verified": (
            'github-bib:https://github.com/rmcgibbo/opt-k/blob/master/paper/bibliography.bib (authors, '
            'doi); pages from NCBI-Codeathons/pubmed-codeathon-team1 PubMed XML'
        ),
    },
    {
        "key": 'cornell1995',
        "text": (
            'Cornell W. D., Cieplak P., Bayly C. I., Gould I. R., Merz K. M., Ferguson D. M., Spellmeyer '
            'D. C., Fox T., Caldwell J. W., Kollman P. A. J. Am. Chem. Soc. 1995, 117, 5179-5197. '
            'doi:10.1021/ja00124a002'
        ),
        "bibtex": (
            '@article{cornell1995,\n  author = {Cornell, W. D. and Cieplak, P. and Bayly, C. I. and '
            'Gould, I. R. and Merz, Jr., K. M. and Ferguson, D. M. and Spellmeyer, D. C. and Fox, T. and '
            'Caldwell, J. W. and Kollman, P. A.},\n  title = {{A Second Generation Force Field for the '
            'Simulation of Proteins, Nucleic Acids, and Organic Molecules}},\n  journal = {Journal of the '
            'American Chemical Society},\n  year = {1995},\n  volume = {117},\n  number = {19},\n  pages '
            '= {5179--5197},\n  doi = {10.1021/ja00124a002}\n}'
        ),
        "doi": '10.1021/ja00124a002',
        "url": '',
        "verified": (
            'ref-list:e8612d02-Refinement_of_the_Cornell_et_al._Nucleic_Acids_Force'
            '_Field_Based_on_Reference_Quantum_Chemical_Calculations_of_Glycosidic_Torsion_Profiles.txt '
            '(ref. 8); doi: https://github.com/lammps/lammps/blob/develop/doc/src/Bibliography.rst'
        ),
    },
    {
        "key": 'wang2000',
        "text": (
            'Wang J., Cieplak P., Kollman P. A. J. Comput. Chem. 2000, 21, 1049-1074. '
            'doi:10.1002/1096-987X(200009)21:12<1049::AID-JCC3>3.0.CO;2-F'
        ),
        "bibtex": (
            '@article{wang2000,\n  author = {Wang, J. and Cieplak, P. and Kollman, P. A.},\n  title = '
            '{{How well does a restrained electrostatic potential ({RESP}) model perform in calculating '
            'conformational energies of organic and biological molecules?}},\n  journal = {Journal of '
            'Computational Chemistry},\n  year = {2000},\n  volume = {21},\n  number = {12},\n  pages = '
            '{1049--1074},\n  doi = {10.1002/1096-987X(200009)21:12<1049::AID-JCC3>3.0.CO;2-F}\n}'
        ),
        "doi": '10.1002/1096-987X(200009)21:12<1049::AID-JCC3>3.0.CO;2-F',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 35); doi: '
            'https://github.com/ComputeCanada/molmodsim-md-theory-lesson-novice'
        ),
    },
    {
        "key": 'perez2007',
        "text": (
            'Pérez A., Marchán I., Svozil D., Šponer J., Cheatham T. E., Laughton C. A., Orozco M. '
            'Biophys. J. 2007, 92, 3817-3829. doi:10.1529/biophysj.106.097782'
        ),
        "bibtex": (
            '@article{perez2007,\n  author = {Pérez, A. and Marchán, I. and Svozil, D. and Šponer, J. and '
            'Cheatham, III, T. E. and Laughton, C. A. and Orozco, M.},\n  title = {{Refinement of the '
            '{AMBER} Force Field for Nucleic Acids: Improving the Description of $\\alpha$/$\\gamma$ '
            'Conformers}},\n  journal = {Biophysical Journal},\n  year = {2007},\n  volume = {92},\n  '
            'number = {11},\n  pages = {3817--3829},\n  doi = {10.1529/biophysj.106.097782}\n}'
        ),
        "doi": '10.1529/biophysj.106.097782',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 36); doi: '
            'https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'zgarbova2011',
        "text": (
            'Zgarbová M., Otyepka M., Šponer J., Mládek A., Banáš P., Cheatham T. E., Jurečka P. J. Chem. '
            'Theory Comput. 2011, 7, 2886-2902. doi:10.1021/ct200162x'
        ),
        "bibtex": (
            '@article{zgarbova2011,\n  author = {Zgarbová, M. and Otyepka, M. and Šponer, J. and Mládek, '
            'A. and Banáš, P. and Cheatham, III, T. E. and Jurečka, P.},\n  title = {{Refinement of the '
            '{Cornell} et al. Nucleic Acids Force Field Based on Reference Quantum Chemical Calculations '
            'of Glycosidic Torsion Profiles}},\n  journal = {Journal of Chemical Theory and '
            'Computation},\n  year = {2011},\n  volume = {7},\n  number = {9},\n  pages = '
            '{2886--2902},\n  doi = {10.1021/ct200162x}\n}'
        ),
        "doi": '10.1021/ct200162x',
        "url": '',
        "verified": (
            'pdf:e8612d02-Refinement_of_the_Cornell_et_al._Nucleic_Acids_Force_Fiel'
            'd_Based_on_Reference_Quantum_Chemical_Calculations_of_Glycosidic_Torsion_Profiles.txt'
        ),
    },
    {
        "key": 'zgarbova2015',
        "text": (
            'Zgarbová M., Šponer J., Otyepka M., Cheatham T. E., Galindo-Murillo R., Jurečka P. J. Chem. '
            'Theory Comput. 2015, 11, 5723-5736. doi:10.1021/acs.jctc.5b00716'
        ),
        "bibtex": (
            '@article{zgarbova2015,\n  author = {Zgarbová, M. and Šponer, J. and Otyepka, M. and Cheatham, III, '
            'T. E. and Galindo-Murillo, R. and Jurečka, P.},\n  title = {{Refinement of the Sugar-Phosphate '
            'Backbone Torsion Beta for AMBER Force Fields Improves the Description of Z- and B-DNA}},\n  '
            'journal = {Journal of Chemical Theory and Computation},\n  year = {2015},\n  volume = {11},\n  '
            'pages = {5723--5736},\n  doi = {10.1021/acs.jctc.5b00716}\n}'
        ),
        "doi": '10.1021/acs.jctc.5b00716',
        "url": '',
        "verified": 'leaprc:AmberTools 26 dat/leap/cmd/leaprc.DNA.OL15 header (journal, volume, first page, year); authors and title not checked against the paper',
    },
    {
        "key": 'zgarbova2021',
        "text": (
            'Zgarbová M., Šponer J., Jurečka P. J. Chem. Theory Comput. 2021, 17, 6292-6301. '
            'doi:10.1021/acs.jctc.1c00697'
        ),
        "bibtex": (
            '@article{zgarbova2021,\n  author = {Zgarbová, M. and Šponer, J. and Jurečka, P.},\n  title = '
            '{{Z-DNA as a Touchstone for Additive Empirical Force Fields and a Refinement of the Alpha/Gamma '
            'DNA Torsions for AMBER}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = '
            '{2021},\n  volume = {17},\n  pages = {6292--6301},\n  doi = {10.1021/acs.jctc.1c00697}\n}'
        ),
        "doi": '10.1021/acs.jctc.1c00697',
        "url": '',
        "verified": 'leaprc:AmberTools 26 dat/leap/cmd/leaprc.DNA.OL21 header (journal, volume, first page, year); authors and title not checked against the paper',
    },
    {
        "key": 'zgarbova2025',
        "text": (
            'Zgarbová M., Šponer J., Jurečka P. J. Chem. Theory Comput. 2025, 21, 833 (the OL24 DNA force '
            'field). doi:10.1021/acs.jctc.4c01100'
        ),
        "bibtex": (
            '@article{zgarbova2025,\n  author = {Zgarbová, M. and Šponer, J. and Jurečka, P.},\n  note = {The '
            'OL24 DNA force field (delta, deoxyribose tau1 and chiOL3)},\n  journal = {Journal of Chemical '
            'Theory and Computation},\n  year = {2025},\n  volume = {21},\n  number = {2},\n  pages = '
            '{833},\n  doi = {10.1021/acs.jctc.4c01100}\n}'
        ),
        "doi": '10.1021/acs.jctc.4c01100',
        "url": 'http://ffol.upol.cz',
        "verified": 'search:abstract of doi 10.1021/acs.jctc.4c01100 (journal, volume, first page, authors); the paper itself not read',
    },
    {
        "key": 'steinbrecher2012',
        "text": (
            'Steinbrecher T., Latzer J., Case D. A. J. Chem. Theory Comput. 2012, 8, 4405-4412. '
            'doi:10.1021/ct300613v'
        ),
        "bibtex": (
            '@article{steinbrecher2012,\n  author = {Steinbrecher, T. and Latzer, J. and Case, D. A.},\n  '
            'title = {{Revised {AMBER} Parameters for Bioorganic Phosphates}},\n  journal = {Journal of '
            'Chemical Theory and Computation},\n  year = {2012},\n  volume = {8},\n  number = {11},\n  '
            'pages = {4405--4412},\n  doi = {10.1021/ct300613v}\n}'
        ),
        "doi": '10.1021/ct300613v',
        "url": '',
        "verified": 'pdf:44e47698-Revised_AMBER_Parameters_for_Bioorganic_Phosphates.txt',
    },
    {
        "key": 'bergonzo2015',
        "text": (
            'Bergonzo C., Cheatham T. E. J. Chem. Theory Comput. 2015, 11, 3969-3972. '
            'doi:10.1021/acs.jctc.5b00444'
        ),
        "bibtex": (
            '@article{bergonzo2015,\n  author = {Bergonzo, C. and Cheatham, III, T. E.},\n  title = '
            '{{Improved Force Field Parameters Lead to a Better Description of {RNA} Structure}},\n  '
            'journal = {Journal of Chemical Theory and Computation},\n  year = {2015},\n  volume = '
            '{11},\n  number = {9},\n  pages = {3969--3972},\n  doi = {10.1021/acs.jctc.5b00444}\n}'
        ),
        "doi": '10.1021/acs.jctc.5b00444',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 25); doi: '
            'https://github.com/hpcanalytics/documentation/blob/master/docs/bms-cpptraj.md'
        ),
    },
    {
        "key": 'aytenfisu2017',
        "text": (
            'Aytenfisu A. H., Spasic A., Grossfield A., Stern H. A., Mathews D. H. J. Chem. Theory '
            'Comput. 2017, 13, 900-915. doi:10.1021/acs.jctc.6b00870'
        ),
        "bibtex": (
            '@article{aytenfisu2017,\n  author = {Aytenfisu, A. H. and Spasic, A. and Grossfield, A. and '
            'Stern, H. A. and Mathews, D. H.},\n  title = {{Revised {RNA} Dihedral Parameters for the '
            '{Amber} Force Field Improve {RNA} Molecular Dynamics}},\n  journal = {Journal of Chemical '
            'Theory and Computation},\n  year = {2017},\n  volume = {13},\n  number = {2},\n  pages = '
            '{900--915},\n  doi = {10.1021/acs.jctc.6b00870}\n}'
        ),
        "doi": '10.1021/acs.jctc.6b00870',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 10); doi: '
            'https://github.com/matsunagalab/mdclaw (citation-audit bib)'
        ),
    },
    {
        "key": 'yildirim2010',
        "text": (
            'Yildirim I., Stern H. A., Kennedy S. D., Tubbs J. D., Turner D. H. J. Chem. Theory Comput. '
            '2010, 6, 1520-1531. doi:10.1021/ct900604a'
        ),
        "bibtex": (
            '@article{yildirim2010,\n  author = {Yildirim, I. and Stern, H. A. and Kennedy, S. D. and '
            'Tubbs, J. D. and Turner, D. H.},\n  title = {{Reparameterization of {RNA} $\\chi$ Torsion '
            'Parameters for the {AMBER} Force Field and Comparison to {NMR} Spectra for Cytidine and '
            'Uridine}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = {2010},\n  '
            'volume = {6},\n  number = {5},\n  pages = {1520--1531},\n  doi = {10.1021/ct900604a}\n}'
        ),
        "doi": '10.1021/ct900604a',
        "url": '',
        "verified": (
            'ref-list:e8612d02-Refinement_of_the_Cornell_et_al._Nucleic_Acids_Force'
            '_Field_Based_on_Reference_Quantum_Chemical_Calculations_of_Glycosidic_Torsion_Profiles.txt '
            '(ref. 45); title/doi: https://github.com/matsunagalab/mdclaw (citation-audit bib)'
        ),
    },
    {
        "key": 'tan2018',
        "text": (
            'Tan D., Piana S., Dirks R. M., Shaw D. E. Proc. Natl. Acad. Sci. U.S.A. 2018, 115, '
            'E1346-E1355. doi:10.1073/pnas.1713027115'
        ),
        "bibtex": (
            '@article{tan2018,\n  author = {Tan, D. and Piana, S. and Dirks, R. M. and Shaw, D. E.},\n  '
            'title = {{{RNA} force field with accuracy comparable to state-of-the-art protein force '
            'fields}},\n  journal = {Proceedings of the National Academy of Sciences of the United States '
            'of America},\n  year = {2018},\n  volume = {115},\n  number = {7},\n  pages = '
            '{E1346--E1355},\n  doi = {10.1073/pnas.1713027115}\n}'
        ),
        "doi": '10.1073/pnas.1713027115',
        "url": '',
        "verified": (
            'ref-list:3d6e7fac-Barnaba-_software_for_analysis_of_nucleic_acid_struc'
            'tures_and_trajectories.txt (doi); ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt '
            '(ref. 11)'
        ),
    },
    {
        "key": 'kuhrova2019',
        "text": (
            'Kührová P., Mlýnský V., Zgarbová M., Krepl M., Bussi G., Best R. B., Otyepka M., Šponer J., '
            'Banáš P. J. Chem. Theory Comput. 2019, 15, 3288-3305. doi:10.1021/acs.jctc.8b00955'
        ),
        "bibtex": (
            '@article{kuhrova2019,\n  author = {Kührová, P. and Mlýnský, V. and Zgarbová, M. and Krepl, '
            'M. and Bussi, G. and Best, R. B. and Otyepka, M. and Šponer, J. and Banáš, P.},\n  title = '
            '{{Improving the Performance of the {Amber} {RNA} Force Field by Tuning the Hydrogen-Bonding '
            'Interactions}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = '
            '{2019},\n  volume = {15},\n  number = {5},\n  pages = {3288--3305},\n  doi = '
            '{10.1021/acs.jctc.8b00955}\n}'
        ),
        "doi": '10.1021/acs.jctc.8b00955',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 14); doi: '
            'https://github.com/plumed/doc-master (GHBFIX page)'
        ),
    },
    {
        "key": 'mlynsky2026',
        "text": (
            'Mlýnský V., Kührová P., Bussi G., Otyepka M., Šponer J., Banáš P. J. Chem. Theory Comput. '
            '2026, 22, 9154-9166. doi:10.1021/acs.jctc.6c00924'
        ),
        "bibtex": (
            '@article{mlynsky2026,\n  author = {Mlýnský, V. and Kührová, P. and Bussi, G. and Otyepka, '
            'M. and Šponer, J. and Banáš, P.},\n  title = {{From {gHBfix} to {NBfix}: Reweighting-Driven '
            'Refinement of Hydrogen-Bond Interactions in {RNA} Force Fields}},\n  journal = {Journal of '
            'Chemical Theory and Computation},\n  year = {2026},\n  volume = {22},\n  number = {17},\n  '
            'pages = {9154--9166},\n  doi = {10.1021/acs.jctc.6c00924}\n}'
        ),
        "doi": '10.1021/acs.jctc.6c00924',
        "url": '',
        "verified": 'web:https://pmc.ncbi.nlm.nih.gov/articles/PMC13564359 (citation line, authors, CC-BY 4.0)',
    },
    {
        "key": 'mlynsky2023',
        "text": (
            'Mlýnský V., Kührová P., Stadlbauer P., Krepl M., Otyepka M., Banáš P., Šponer J. J. Chem. '
            'Theory Comput. 2023, 19, 8423-8433. doi:10.1021/acs.jctc.3c00990'
        ),
        "bibtex": (
            '@article{mlynsky2023,\n  author = {Mlýnský, V. and Kührová, P. and Stadlbauer, P. and Krepl, '
            'M. and Otyepka, M. and Banáš, P. and Šponer, J.},\n  title = {{Simple Adjustment of '
            'Intranucleotide Base-Phosphate Interaction in the {OL3} {AMBER} Force Field Improves {RNA} '
            'Simulations}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = '
            '{2023},\n  volume = {19},\n  number = {22},\n  pages = {8423--8433},\n  doi = '
            '{10.1021/acs.jctc.3c00990}\n}'
        ),
        "doi": '10.1021/acs.jctc.3c00990',
        "url": '',
        "verified": 'pdf:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt',
    },
    {
        "key": 'hopkins2015',
        "text": (
            'Hopkins C. W., Le Grand S., Walker R. C., Roitberg A. E. J. Chem. Theory Comput. 2015, 11, '
            '1864-1874. doi:10.1021/ct5010406'
        ),
        "bibtex": (
            '@article{hopkins2015,\n  author = {Hopkins, C. W. and {Le Grand}, S. and Walker, R. C. and '
            'Roitberg, A. E.},\n  title = {{Long-Time-Step Molecular Dynamics through Hydrogen Mass '
            'Repartitioning}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = '
            '{2015},\n  volume = {11},\n  number = {4},\n  pages = {1864--1874},\n  doi = '
            '{10.1021/ct5010406}\n}'
        ),
        "doi": '10.1021/ct5010406',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 52); doi: '
            'https://github.com/MobleyLab/basic_simulation_training/blob/master/paper/basic_training.bib'
        ),
    },
    {
        "key": 'jorgensen1983',
        "text": (
            'Jorgensen W. L., Chandrasekhar J., Madura J. D., Impey R. W., Klein M. L. J. Chem. Phys. '
            '1983, 79, 926-935. doi:10.1063/1.445869'
        ),
        "bibtex": (
            '@article{jorgensen1983,\n  author = {Jorgensen, W. L. and Chandrasekhar, J. and Madura, J. '
            'D. and Impey, R. W. and Klein, M. L.},\n  title = {{Comparison of simple potential functions '
            'for simulating liquid water}},\n  journal = {The Journal of Chemical Physics},\n  year = '
            '{1983},\n  volume = {79},\n  number = {2},\n  pages = {926--935},\n  doi = '
            '{10.1063/1.445869}\n}'
        ),
        "doi": '10.1063/1.445869',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 51); doi: '
            'https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'berendsen1987',
        "text": (
            'Berendsen H. J. C., Grigera J. R., Straatsma T. P. J. Phys. Chem. 1987, 91, 6269-6271. '
            'doi:10.1021/j100308a038'
        ),
        "bibtex": (
            '@article{berendsen1987,\n  author = {Berendsen, H. J. C. and Grigera, J. R. and Straatsma, '
            'T. P.},\n  title = {{The missing term in effective pair potentials}},\n  journal = {The '
            'Journal of Physical Chemistry},\n  year = {1987},\n  volume = {91},\n  number = {24},\n  '
            'pages = {6269--6271},\n  doi = {10.1021/j100308a038}\n}'
        ),
        "doi": '10.1021/j100308a038',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 50); doi: '
            'https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'izadi2014',
        "text": (
            'Izadi S., Anandakrishnan R., Onufriev A. V. J. Phys. Chem. Lett. 2014, 5, 3863-3871. '
            'doi:10.1021/jz501780a'
        ),
        "bibtex": (
            '@article{izadi2014,\n  author = {Izadi, S. and Anandakrishnan, R. and Onufriev, A. V.},\n  '
            'title = {{Building Water Models: A Different Approach}},\n  journal = {The Journal of '
            'Physical Chemistry Letters},\n  year = {2014},\n  volume = {5},\n  number = {21},\n  pages = '
            '{3863--3871},\n  doi = {10.1021/jz501780a}\n}'
        ),
        "doi": '10.1021/jz501780a',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 26); doi: '
            'https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'izadi2016',
        "text": 'Izadi S., Onufriev A. V. J. Chem. Phys. 2016, 145, 074501. doi:10.1063/1.4960175',
        "bibtex": (
            '@article{izadi2016,\n  author = {Izadi, S. and Onufriev, A. V.},\n  title = {{Accuracy limit '
            'of rigid 3-point water models}},\n  journal = {The Journal of Chemical Physics},\n  year = '
            '{2016},\n  volume = {145},\n  number = {7},\n  pages = {074501},\n  doi = '
            '{10.1063/1.4960175}\n}'
        ),
        "doi": '10.1063/1.4960175',
        "url": '',
        "verified": (
            'github-bib:https://github.com/matsunagalab/mdclaw/blob/main/mdclaw/evidence/references.bib'
        ),
    },
    {
        "key": 'horn2004',
        "text": (
            'Horn H. W., Swope W. C., Pitera J. W., Madura J. D., Dick T. J., Hura G. L., Head-Gordon T. '
            'J. Chem. Phys. 2004, 120, 9665-9678. doi:10.1063/1.1683075'
        ),
        "bibtex": (
            '@article{horn2004,\n  author = {Horn, H. W. and Swope, W. C. and Pitera, J. W. and Madura, '
            'J. D. and Dick, T. J. and Hura, G. L. and Head-Gordon, T.},\n  title = {{Development of an '
            'improved four-site water model for biomolecular simulations: {TIP4P-Ew}}},\n  journal = {The '
            'Journal of Chemical Physics},\n  year = {2004},\n  volume = {120},\n  number = {20},\n  '
            'pages = {9665--9678},\n  doi = {10.1063/1.1683075}\n}'
        ),
        "doi": '10.1063/1.1683075',
        "url": '',
        "verified": (
            'ref-list:5195daf9-Grotz__Schwierz_JCTC_18_526_2022_SPC-E_TIP3P-FB_TIP4P-Ew_and_TIP4P-D.txt '
            '(ref. 49); doi: https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'wang2014',
        "text": (
            'Wang L.-P., Martinez T. J., Pande V. S. J. Phys. Chem. Lett. 2014, 5, 1885-1891. '
            'doi:10.1021/jz500737m'
        ),
        "bibtex": (
            '@article{wang2014,\n  author = {Wang, L.-P. and Martinez, T. J. and Pande, V. S.},\n  title '
            '= {{Building Force Fields: An Automatic, Systematic, and Reproducible Approach}},\n  journal '
            '= {The Journal of Physical Chemistry Letters},\n  year = {2014},\n  volume = {5},\n  number '
            '= {11},\n  pages = {1885--1891},\n  doi = {10.1021/jz500737m}\n}'
        ),
        "doi": '10.1021/jz500737m',
        "url": '',
        "verified": (
            'ref-list:5195daf9-Grotz__Schwierz_JCTC_18_526_2022_SPC-E_TIP3P-FB_TIP4P-Ew_and_TIP4P-D.txt '
            '(ref. 47); doi: https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'piana2015',
        "text": (
            'Piana S., Donchev A. G., Robustelli P., Shaw D. E. J. Phys. Chem. B 2015, 119, 5113-5123. '
            'doi:10.1021/jp508971m'
        ),
        "bibtex": (
            '@article{piana2015,\n  author = {Piana, S. and Donchev, A. G. and Robustelli, P. and Shaw, '
            'D. E.},\n  title = {{Water dispersion interactions strongly influence simulated structural '
            'properties of disordered protein states}},\n  journal = {The Journal of Physical Chemistry '
            'B},\n  year = {2015},\n  volume = {119},\n  pages = {5113--5123},\n  doi = '
            '{10.1021/jp508971m}\n}'
        ),
        "doi": '10.1021/jp508971m',
        "url": '',
        "verified": (
            'ref-list:5195daf9-Grotz__Schwierz_JCTC_18_526_2022_SPC-E_TIP3P-FB_TIP4P-Ew_and_TIP4P-D.txt '
            '(ref. 50); doi: https://github.com/Becksteinlab/MDPOW (tip4pd.itp)'
        ),
    },
    {
        "key": 'abascal2005',
        "text": 'Abascal J. L. F., Vega C. J. Chem. Phys. 2005, 123, 234505. doi:10.1063/1.2121687',
        "bibtex": (
            '@article{abascal2005,\n  author = {Abascal, J. L. F. and Vega, C.},\n  title = {{A general '
            'purpose model for the condensed phases of water: {TIP4P/2005}}},\n  journal = {The Journal '
            'of Chemical Physics},\n  year = {2005},\n  volume = {123},\n  number = {23},\n  pages = '
            '{234505},\n  doi = {10.1063/1.2121687}\n}'
        ),
        "doi": '10.1063/1.2121687',
        "url": '',
        "verified": 'pdf:47ea09d5-A_general_purpose_model_for_the_condensed_phases_of_water_TIP4P-2005.txt',
    },
    {
        "key": 'joung2008',
        "text": 'Joung I. S., Cheatham T. E. J. Phys. Chem. B 2008, 112, 9020-9041. doi:10.1021/jp8001614',
        "bibtex": (
            '@article{joung2008,\n  author = {Joung, I. S. and Cheatham, III, T. E.},\n  title = '
            '{{Determination of Alkali and Halide Monovalent Ion Parameters for Use in Explicitly '
            'Solvated Biomolecular Simulations}},\n  journal = {The Journal of Physical Chemistry B},\n  '
            'year = {2008},\n  volume = {112},\n  number = {30},\n  pages = {9020--9041},\n  doi = '
            '{10.1021/jp8001614}\n}'
        ),
        "doi": '10.1021/jp8001614',
        "url": '',
        "verified": (
            'ref-list:f492e4a0-Zgarbov__et_al._JCTC_7_2886_2011_OL3.txt (ref. 41); doi: '
            'https://github.com/matsunagalab/mdclaw (references.bib)'
        ),
    },
    {
        "key": 'beglov1994',
        "text": 'Beglov D., Roux B. J. Chem. Phys. 1994, 100, 9050-9063. doi:10.1063/1.466711',
        "bibtex": (
            '@article{beglov1994,\n  author = {Beglov, D. and Roux, B.},\n  title = {{Finite representation '
            'of an infinite bulk system: Solvent boundary potential for computer simulations}},\n  journal = '
            '{The Journal of Chemical Physics},\n  year = {1994},\n  volume = {100},\n  number = {12},\n  '
            'pages = {9050--9063},\n  doi = {10.1063/1.466711}\n}'
        ),
        "doi": '10.1063/1.466711',
        "url": '',
        "verified": (
            'crossref:https://api.crossref.org/works/10.1063/1.466711; AmberTools 26 dat/leap/parm/'
            'frcmod.ions_charmm22 header (authors, journal, volume, pages, year)'
        ),
    },
    {
        "key": 'li2013',
        "text": (
            'Li P., Roberts B. P., Chakravorty D. K., Merz K. M. J. Chem. Theory Comput. 2013, 9, '
            '2733-2748. doi:10.1021/ct400146w'
        ),
        "bibtex": (
            '@article{li2013,\n  author = {Li, P. and Roberts, B. P. and Chakravorty, D. K. and Merz, '
            'Jr., K. M.},\n  title = {{Rational Design of Particle Mesh {Ewald} Compatible '
            '{Lennard-Jones} Parameters for +2 Metal Cations in Explicit Solvent}},\n  journal = {Journal '
            'of Chemical Theory and Computation},\n  year = {2013},\n  volume = {9},\n  number = {6},\n  '
            'pages = {2733--2748},\n  doi = {10.1021/ct400146w}\n}'
        ),
        "doi": '10.1021/ct400146w',
        "url": '',
        "verified": (
            'ref-list:6c652cd2-Grotz__Schwierz_J._Chem._Phys._156_114501_2022_OPC_a'
            'nd_the_transfer_of_the_SPC-E_values.txt; doi: https://github.com/duartegroup/metallicious '
            '(docs/source/usage.rst)'
        ),
    },
    {
        "key": 'li2014',
        "text": 'Li P., Merz K. M. J. Chem. Theory Comput. 2014, 10, 289-297. doi:10.1021/ct400751u',
        "bibtex": (
            '@article{li2014,\n  author = {Li, P. and Merz, Jr., K. M.},\n  title = {{Taking into Account '
            'the Ion-Induced Dipole Interaction in the Nonbonded Model of Ions}},\n  journal = {Journal '
            'of Chemical Theory and Computation},\n  year = {2014},\n  volume = {10},\n  number = {1},\n  '
            'pages = {289--297},\n  doi = {10.1021/ct400751u}\n}'
        ),
        "doi": '10.1021/ct400751u',
        "url": '',
        "verified": (
            'ref-list:deb341ad-Grotz_Cruz-Le_n__Schwierz_JCTC_17_2530_2021_si_001.txt (ref. 6); doi: '
            'https://github.com/matsunagalab/mdclaw (citation-audit bib)'
        ),
    },
    {
        "key": 'grotz2021',
        "text": (
            'Grotz K. K., Cruz-León S., Schwierz N. J. Chem. Theory Comput. 2021, 17, 2530-2540. '
            'doi:10.1021/acs.jctc.0c01281'
        ),
        "bibtex": (
            '@article{grotz2021,\n  author = {Grotz, K. K. and Cruz-León, S. and Schwierz, N.},\n  title '
            '= {{Optimized Magnesium Force Field Parameters for Biomolecular Simulations with Accurate '
            'Solvation, Ion-Binding, and Water-Exchange Properties}},\n  journal = {Journal of Chemical '
            'Theory and Computation},\n  year = {2021},\n  volume = {17},\n  pages = {2530--2540},\n  doi '
            '= {10.1021/acs.jctc.0c01281}\n}'
        ),
        "doi": '10.1021/acs.jctc.0c01281',
        "url": '',
        "verified": (
            'ref-list:5195daf9-Grotz__Schwierz_JCTC_18_526_2022_SPC-E_TIP3P-FB_TIP4P-Ew_and_TIP4P-D.txt '
            '(ref. 26); doi: https://github.com/bio-phys/Magnesium-FFs (README.md)'
        ),
    },
    {
        "key": 'grotz2022',
        "text": (
            'Grotz K. K., Schwierz N. J. Chem. Theory Comput. 2022, 18, 526-537. '
            'doi:10.1021/acs.jctc.1c00791'
        ),
        "bibtex": (
            '@article{grotz2022,\n  author = {Grotz, K. K. and Schwierz, N.},\n  title = {{Optimized '
            'Magnesium Force Field Parameters for Biomolecular Simulations with Accurate Solvation, '
            'Ion-Binding, and Water-Exchange Properties in {SPC/E}, {TIP3P-fb}, {TIP4P/2005}, {TIP4P-Ew}, '
            'and {TIP4P-D}}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = '
            '{2022},\n  volume = {18},\n  number = {1},\n  pages = {526--537},\n  doi = '
            '{10.1021/acs.jctc.1c00791}\n}'
        ),
        "doi": '10.1021/acs.jctc.1c00791',
        "url": '',
        "verified": 'pdf:5195daf9-Grotz__Schwierz_JCTC_18_526_2022_SPC-E_TIP3P-FB_TIP4P-Ew_and_TIP4P-D.txt',
    },
    {
        "key": 'grotz2022b',
        "text": 'Grotz K. K., Schwierz N. J. Chem. Phys. 2022, 156, 114501. doi:10.1063/5.0087292',
        "bibtex": (
            '@article{grotz2022b,\n  author = {Grotz, K. K. and Schwierz, N.},\n  title = {{Magnesium '
            'force fields for {OPC} water with accurate solvation, ion-binding, and water-exchange '
            'properties: Successful transfer from {SPC/E}}},\n  journal = {The Journal of Chemical '
            'Physics},\n  year = {2022},\n  volume = {156},\n  number = {11},\n  pages = {114501},\n  doi '
            '= {10.1063/5.0087292}\n}'
        ),
        "doi": '10.1063/5.0087292',
        "url": '',
        "verified": (
            'pdf:6c652cd2-Grotz__Schwierz_J._Chem._Phys._156_114501_2022_OPC_and_th'
            'e_transfer_of_the_SPC-E_values.txt'
        ),
    },
    {
        "key": 'dudek2017',
        "text": 'Dudek M., Trylska J. J. Chem. Theory Comput. 2017, 13. doi:10.1021/acs.jctc.6b01075',
        "bibtex": (
            '@article{dudek2017,\n  author = {Dudek, M. and Trylska, J.},\n  title = {{Molecular Dynamics '
            'Simulations of {L-RNA} Involving Homo- and Heterochiral Complexes}},\n  journal = {Journal '
            'of Chemical Theory and Computation},\n  year = {2017},\n  volume = {13},\n  doi = '
            '{10.1021/acs.jctc.6b01075}\n}'
        ),
        "doi": '10.1021/acs.jctc.6b01075',
        "url": '',
        "verified": (
            'repo:https://github.com/martadudek/lrna-amber (README.md, local copy '
            'ext/lrna-amber/README.md); volume from year'
        ),
    },
    {
        "key": 'leman2020',
        "text": (
            'Leman J. K., Weitzner B. D., Lewis S. M., Adolf-Bryfogle J., Alam N., Alford R. F., '
            'Aprahamian M., Baker D., Barlow K. A., Barth P., et al. Nat. Methods 2020, 17, 665-680. '
            'doi:10.1038/s41592-020-0848-2'
        ),
        "bibtex": (
            '@article{leman2020,\n  author = {Leman, J. K. and Weitzner, B. D. and Lewis, S. M. and '
            'Adolf-Bryfogle, J. and Alam, N. and Alford, R. F. and Aprahamian, M. and Baker, D. and '
            'Barlow, K. A. and Barth, P. and others},\n  title = {{Macromolecular modeling and design in '
            '{Rosetta}: recent methods and frameworks}},\n  journal = {Nature Methods},\n  year = '
            '{2020},\n  volume = {17},\n  number = {7},\n  pages = {665--680},\n  doi = '
            '{10.1038/s41592-020-0848-2}\n}'
        ),
        "doi": '10.1038/s41592-020-0848-2',
        "url": '',
        "verified": (
            'repo:https://raw.githubusercontent.com/RosettaCommons/rosetta/main/CITING_ROSETTA.md; first '
            'ten authors: https://github.com/sergio-santos-group/ProtoSyn.jl (paper/ref.bib)'
        ),
    },
    {
        "key": 'watkins2020',
        "text": (
            'Watkins A. M., Rangan R., Das R. Structure 2020, 28, 963-976. doi:10.1016/j.str.2020.05.011'
        ),
        "bibtex": (
            '@article{watkins2020,\n  author = {Watkins, A. M. and Rangan, R. and Das, R.},\n  title = '
            '{{{FARFAR2}: Improved De Novo {Rosetta} Prediction of Complex Global {RNA} Folds}},\n  '
            'journal = {Structure},\n  year = {2020},\n  volume = {28},\n  pages = {963--976},\n  doi = '
            '{10.1016/j.str.2020.05.011}\n}'
        ),
        "doi": '10.1016/j.str.2020.05.011',
        "url": '',
        "verified": 'repo:https://github.com/RosettaCommons/documentation (FARFAR2.md)',
    },
    {
        "key": 'lu2015',
        "text": (
            'Lu X.-J., Bussemaker H. J., Olson W. K. Nucleic Acids Res. 2015, 43, e142. '
            'doi:10.1093/nar/gkv716'
        ),
        "bibtex": (
            '@article{lu2015,\n  author = {Lu, X.-J. and Bussemaker, H. J. and Olson, W. K.},\n  title = '
            '{{{DSSR}: an integrated software tool for dissecting the spatial structure of {RNA}}},\n  '
            'journal = {Nucleic Acids Research},\n  year = {2015},\n  volume = {43},\n  pages = '
            '{e142},\n  doi = {10.1093/nar/gkv716}\n}'
        ),
        "doi": '10.1093/nar/gkv716',
        "url": '',
        "verified": (
            'ref-list:3d6e7fac-Barnaba-_software_for_analysis_of_nucleic_acid_struc'
            'tures_and_trajectories.txt'
        ),
    },
    {
        "key": 'boniecki2016',
        "text": (
            'Boniecki M. J., Lach G., Dawson W. K., Tomala K., Lukasz P., Soltysinski T., Rother K. M., '
            'Bujnicki J. M. Nucleic Acids Res. 2016, 44, e63. doi:10.1093/nar/gkv1479'
        ),
        "bibtex": (
            '@article{boniecki2016,\n  author = {Boniecki, M. J. and Lach, G. and Dawson, W. K. and '
            'Tomala, K. and Lukasz, P. and Soltysinski, T. and Rother, K. M. and Bujnicki, J. M.},\n  '
            'title = {{{SimRNA}: a coarse-grained method for {RNA} folding simulations and {3D} structure '
            'prediction}},\n  journal = {Nucleic Acids Research},\n  year = {2016},\n  volume = {44},\n  '
            'number = {7},\n  pages = {e63},\n  doi = {10.1093/nar/gkv1479}\n}'
        ),
        "doi": '10.1093/nar/gkv1479',
        "url": '',
        "verified": (
            'repo:https://github.com/mmagnus/rna-tools (notes/SimRNA_and_SimRNAweb.md); authors: '
            'https://github.com/ViennaRNA/ernwin (doc/bvht.rst)'
        ),
    },
    {
        "key": 'yesselman2019',
        "text": (
            "Yesselman J. D., Eiler D., Carlson E. D., Gotrik M. R., d'Aquino A. E., Ooms A. N., Kladwang "
            'W., Carlson P. D., Shi X., Costantino D. A., et al. Nat. Nanotechnol. 2019, 14, 866-873. '
            'doi:10.1038/s41565-019-0517-8'
        ),
        "bibtex": (
            '@article{yesselman2019,\n  author = {Yesselman, J. D. and Eiler, D. and Carlson, E. D. and '
            "Gotrik, M. R. and d'Aquino, A. E. and Ooms, A. N. and Kladwang, W. and Carlson, P. D. and "
            'Shi, X. and Costantino, D. A. and Herschlag, D. and Lucks, J. B. and Jewett, M. C. and '
            'Kieft, J. S. and Das, R.},\n  title = {{Computational design of three-dimensional {RNA} '
            'structure and function}},\n  journal = {Nature Nanotechnology},\n  year = {2019},\n  volume '
            '= {14},\n  pages = {866--873},\n  doi = {10.1038/s41565-019-0517-8}\n}'
        ),
        "doi": '10.1038/s41565-019-0517-8',
        "url": '',
        "verified": (
            'repo:https://github.com/CHTC/Articles (2021-08-10-Science-Gateway.md); authors: '
            'https://github.com/rnabioco/rbi-website (pmid-31427748)'
        ),
    },
    {
        "key": 'humphrey1996',
        "text": (
            'Humphrey W., Dalke A., Schulten K. J. Mol. Graph. 1996, 14, 33-38. '
            'doi:10.1016/0263-7855(96)00018-5'
        ),
        "bibtex": (
            '@article{humphrey1996,\n  author = {Humphrey, W. and Dalke, A. and Schulten, K.},\n  title = '
            '{{{VMD}: Visual Molecular Dynamics}},\n  journal = {Journal of Molecular Graphics},\n  year '
            '= {1996},\n  volume = {14},\n  number = {1},\n  pages = {33--38},\n  doi = '
            '{10.1016/0263-7855(96)00018-5}\n}'
        ),
        "doi": '10.1016/0263-7855(96)00018-5',
        "url": '',
        "verified": (
            'repo:VMD source vmd.C startup banner (citations03/repos/vmd_vmd.C); doi: '
            'https://github.com/Colvars/colvars (src/colvarmodule_refs.h)'
        ),
    },
    {
        "key": 'stone1998',
        "text": (
            'Stone J. E. An Efficient Library for Parallel Ray Tracing and Animation. MS thesis, Computer '
            'Science Department, University of Missouri-Rolla, 1998.'
        ),
        "bibtex": (
            '@mastersthesis{stone1998,\n  author = {Stone, J. E.},\n  title = {{An Efficient Library for '
            'Parallel Ray Tracing and Animation}},\n  school = {Computer Science Department, University '
            'of Missouri-Rolla},\n  year = {1998},\n  month = apr\n}'
        ),
        "doi": '',
        "url": '',
        "verified": 'repo:https://github.com/Eigenstate/vmd-python (vmd_src/src/OSPRayRenderer.h header)',
    },
    {
        "key": 'abraham2015',
        "text": (
            'Abraham M. J., Murtola T., Schulz R., Páll S., Smith J. C., Hess B., Lindahl E. SoftwareX '
            '2015, 1-2, 19-25. doi:10.1016/j.softx.2015.06.001'
        ),
        "bibtex": (
            '@article{abraham2015,\n  author = {Abraham, M. J. and Murtola, T. and Schulz, R. and Páll, '
            'S. and Smith, J. C. and Hess, B. and Lindahl, E.},\n  title = {{{GROMACS}: High performance '
            'molecular simulations through multi-level parallelism from laptops to supercomputers}},\n  '
            'journal = {SoftwareX},\n  year = {2015},\n  volume = {1-2},\n  pages = {19--25},\n  doi = '
            '{10.1016/j.softx.2015.06.001}\n}'
        ),
        "doi": '10.1016/j.softx.2015.06.001',
        "url": '',
        "verified": (
            'ref-list:3d6e7fac-Barnaba-_software_for_analysis_of_nucleic_acid_struc'
            'tures_and_trajectories.txt; '
            'ref-list:6c652cd2-Grotz__Schwierz_J._Chem._Phys._156_114501_2022_OPC_a'
            'nd_the_transfer_of_the_SPC-E_values.txt'
        ),
    },
    {
        "key": 'sousadasilva2012',
        "text": (
            'Sousa da Silva A. W., Vranken W. F. BMC Res. Notes 2012, 5, 367. doi:10.1186/1756-0500-5-367'
        ),
        "bibtex": (
            '@article{sousadasilva2012,\n  author = {{Sousa da Silva}, A. W. and Vranken, W. F.},\n  '
            'title = {{{ACPYPE} - {AnteChamber} {PYthon} Parser {interfacE}}},\n  journal = {BMC Research '
            'Notes},\n  year = {2012},\n  volume = {5},\n  pages = {367},\n  doi = '
            '{10.1186/1756-0500-5-367}\n}'
        ),
        "doi": '10.1186/1756-0500-5-367',
        "url": '',
        "verified": 'repo:https://raw.githubusercontent.com/alanwilter/acpype/master/README.md',
    },
    {
        "key": 'bottaro2019',
        "text": (
            'Bottaro S., Bussi G., Pinamonti G., Reißer S., Boomsma W., Lindorff-Larsen K. RNA 2019, 25, '
            '219-231. doi:10.1261/rna.067678.118'
        ),
        "bibtex": (
            '@article{bottaro2019,\n  author = {Bottaro, S. and Bussi, G. and Pinamonti, G. and Reißer, '
            'S. and Boomsma, W. and Lindorff-Larsen, K.},\n  title = {{Barnaba: software for analysis of '
            'nucleic acid structures and trajectories}},\n  journal = {RNA},\n  year = {2019},\n  volume '
            '= {25},\n  number = {2},\n  pages = {219--231},\n  doi = {10.1261/rna.067678.118}\n}'
        ),
        "doi": '10.1261/rna.067678.118',
        "url": '',
        "verified": (
            'pdf:3d6e7fac-Barnaba-_software_for_analysis_of_nucleic_acid_structures_and_trajectories.txt'
        ),
    },
    {
        "key": 'arnott1972',
        "text": 'Arnott S., Hukins D. W. L., Dover S. D. Biochem. Biophys. Res. Commun. 1972, 48, 1392-1399. doi:10.1016/0006-291X(72)90867-4',
        "bibtex": '@article{arnott1972,\n  author = {Arnott, S. and Hukins, D. W. L. and Dover, S. D.},\n  title = {{Optimised parameters for RNA double-helices}},\n  journal = {Biochemical and Biophysical Research Communications},\n  year = {1972},\n  volume = {48},\n  pages = {1392--1399},\n  doi = {10.1016/0006-291X(72)90867-4}\n}',
        "doi": '10.1016/0006-291X(72)90867-4',
        "url": '',
        "verified": 'pdf:db976374-Optimised_parameters_for_RNA_double-helices_1972.pdf',
    },
    {
        "key": 'arnott1972dna',
        "text": (
            'Arnott S., Hukins D. W. L. Biochem. Biophys. Res. Commun. 1972, 47, 1504-1509. '
            'doi:10.1016/0006-291X(72)90243-4'
        ),
        "bibtex": (
            '@article{arnott1972dna,\n  author = {Arnott, S. and Hukins, D. W. L.},\n  title = {{Optimised '
            'parameters for A-DNA and B-DNA}},\n  journal = {Biochemical and Biophysical Research '
            'Communications},\n  year = {1972},\n  volume = {47},\n  pages = {1504--1509},\n  doi = '
            '{10.1016/0006-291X(72)90243-4}\n}'
        ),
        "doi": '10.1016/0006-291X(72)90243-4',
        "url": '',
        "verified": 'memory',
    },
    {
        "key": 'liebschner2019phenix',
        "text": 'Liebschner D., Afonine P. V., Baker M. L., Bunkóczi G., Chen V. B., Croll T. I., Hintze B., Hung L.-W., Jain S., McCoy A. J., Moriarty N. W., Oeffner R. D., Poon B. K., Prisant M. G., Read R. J., Richardson J. S., Richardson D. C., Sammito M. D., Sobolev O. V., Stockwell D. H., Terwilliger T. C., Urzhumtsev A. G., Videau L. L., Williams C. J., Adams P. D. Acta Cryst. D 2019, 75, 861-877. doi:10.1107/S2059798319011471',
        "bibtex": '@article{liebschner2019phenix,\n  author = {Liebschner, D. and Afonine, P. V. and Baker, M. L. and Bunkóczi, G. and Chen, V. B. and Croll, T. I. and Hintze, B. and Hung, L.-W. and Jain, S. and McCoy, A. J. and Moriarty, N. W. and Oeffner, R. D. and Poon, B. K. and Prisant, M. G. and Read, R. J. and Richardson, J. S. and Richardson, D. C. and Sammito, M. D. and Sobolev, O. V. and Stockwell, D. H. and Terwilliger, T. C. and Urzhumtsev, A. G. and Videau, L. L. and Williams, C. J. and Adams, P. D.},\n  title = {{Macromolecular structure determination using X-rays, neutrons and electrons: recent developments in Phenix}},\n  journal = {Acta Crystallographica Section D},\n  year = {2019},\n  volume = {75},\n  pages = {861--877},\n  doi = {10.1107/S2059798319011471}\n}',
        "doi": '10.1107/S2059798319011471',
        "url": '',
        "verified": 'pdf:eb6f6a68-Macromolecular_structure_determination_using_X-rays_neutrons_and_electrons_recent_developments_in_Phenix.pdf',
    },
    {
        "key": 'afonine2018rsr',
        "text": 'Afonine P. V., Poon B. K., Read R. J., Sobolev O. V., Terwilliger T. C., Urzhumtsev A., Adams P. D. Acta Cryst. D 2018, 74, 531-544. doi:10.1107/S2059798318006551',
        "bibtex": '@article{afonine2018rsr,\n  author = {Afonine, P. V. and Poon, B. K. and Read, R. J. and Sobolev, O. V. and Terwilliger, T. C. and Urzhumtsev, A. and Adams, P. D.},\n  title = {{Real-space refinement in PHENIX for cryo-EM and crystallography}},\n  journal = {Acta Crystallographica Section D},\n  year = {2018},\n  volume = {74},\n  pages = {531--544},\n  doi = {10.1107/S2059798318006551}\n}',
        "doi": '10.1107/S2059798318006551',
        "url": '',
        "verified": 'pdf:5f7a240d-Real-space_refinement_in_PHENIX_for_cryo-EM_and_crystallography_2018.pdf',
    },
    {
        "key": 'emsley2010coot',
        "text": 'Emsley P., Lohkamp B., Scott W. G., Cowtan K. Acta Cryst. D 2010, 66, 486-501. doi:10.1107/S0907444910007493',
        "bibtex": '@article{emsley2010coot,\n  author = {Emsley, P. and Lohkamp, B. and Scott, W. G. and Cowtan, K.},\n  title = {{Features and development of Coot}},\n  journal = {Acta Crystallographica Section D},\n  year = {2010},\n  volume = {66},\n  pages = {486--501},\n  doi = {10.1107/S0907444910007493}\n}',
        "doi": '10.1107/S0907444910007493',
        "url": '',
        "verified": 'pdf:a065d146-Features_and_development_of_Coot_2010.pdf',
    },
    {
        "key": 'casanal2020coot',
        "text": 'Casañal A., Lohkamp B., Emsley P. Protein Sci. 2020, 29, 1055-1064. doi:10.1002/pro.3791',
        "bibtex": '@article{casanal2020coot,\n  author = {Casañal, A. and Lohkamp, B. and Emsley, P.},\n  title = {{Current developments in Coot for macromolecular model building of Electron Cryo-microscopy and Crystallographic Data}},\n  journal = {Protein Science},\n  year = {2020},\n  volume = {29},\n  pages = {1055--1064},\n  doi = {10.1002/pro.3791}\n}',
        "doi": '10.1002/pro.3791',
        "url": '',
        "verified": 'pdf:8e9c26f4-Protein_Science_-_2019_-_Casa_al_-_Current_developments_in_Coot_for_macromolecular_model_building_of_Electron.pdf',
    },
    {
        "key": 'long2017acedrg',
        "text": 'Long F., Nicholls R. A., Emsley P., Gražulis S., Merkys A., Vaitkus A., Murshudov G. N. Acta Cryst. D 2017, 73, 112-122. doi:10.1107/S2059798317000067',
        "bibtex": '@article{long2017acedrg,\n  author = {Long, F. and Nicholls, R. A. and Emsley, P. and Gražulis, S. and Merkys, A. and Vaitkus, A. and Murshudov, G. N.},\n  title = {{AceDRG: a stereochemical description generator for ligands}},\n  journal = {Acta Crystallographica Section D},\n  year = {2017},\n  volume = {73},\n  pages = {112--122},\n  doi = {10.1107/S2059798317000067}\n}',
        "doi": '10.1107/S2059798317000067',
        "url": '',
        "verified": 'pdf:25a6338c-AceDRG-_a_stereochemical_description_generator_for_ligands_2017.pdf',
    },
    {
        "key": 'agirre2023ccp4',
        "text": 'Agirre J., et al. Acta Cryst. D 2023, 79, 449-461. doi:10.1107/S2059798323003595',
        "bibtex": '@article{agirre2023ccp4,\n  author = {Agirre, J. and others},\n  title = {{The CCP4 suite: integrative software for macromolecular crystallography}},\n  journal = {Acta Crystallographica Section D},\n  year = {2023},\n  volume = {79},\n  pages = {449--461},\n  doi = {10.1107/S2059798323003595}\n}',
        "doi": '10.1107/S2059798323003595',
        "url": '',
        "verified": 'pdf:36fbeba5-The_CCP4_suite_integrative_software_for_macromolecular_crystallography_2023.pdf',
    },
    {
        "key": 'moriarty2009elbow',
        "text": 'Moriarty N. W., Grosse-Kunstleve R. W., Adams P. D. Acta Cryst. D 2009, 65, 1074-1080. doi:10.1107/S0907444909029436',
        "bibtex": '@article{moriarty2009elbow,\n  author = {Moriarty, N. W. and Grosse-Kunstleve, R. W. and Adams, P. D.},\n  title = {{electronic Ligand Builder and Optimization Workbench (eLBOW): a tool for ligand coordinate and restraint generation}},\n  journal = {Acta Crystallographica Section D},\n  year = {2009},\n  volume = {65},\n  pages = {1074--1080},\n  doi = {10.1107/S0907444909029436}\n}',
        "doi": '10.1107/S0907444909029436',
        "url": '',
        "verified": 'pdf:dd9b6037-electronic_Ligand_Builder_and_Optimization_Workbench_eLBOW_a_tool_for_ligand_coordinate_and_restraint_generation_2009.pdf',
    },
    {
        "key": 'westbrook2015ccd',
        "text": 'Westbrook J. D., Shao C., Feng Z., Zhuravleva M., Velankar S., Young J. Bioinformatics 2015, 31, 1274-1278. doi:10.1093/bioinformatics/btu789',
        "bibtex": '@article{westbrook2015ccd,\n  author = {Westbrook, J. D. and Shao, C. and Feng, Z. and Zhuravleva, M. and Velankar, S. and Young, J.},\n  title = {{The chemical component dictionary: complete descriptions of constituent molecules in experimentally determined 3D macromolecules in the Protein Data Bank}},\n  journal = {Bioinformatics},\n  year = {2015},\n  volume = {31},\n  pages = {1274--1278},\n  doi = {10.1093/bioinformatics/btu789}\n}',
        "doi": '10.1093/bioinformatics/btu789',
        "url": '',
        "verified": 'pdf:21b189ac-The_chemical_component_dictionary_complete_descriptions_of_constituent_molecules_in_experimentally_determined_3D_macromolecules_in_the_Protein_Data_Bank_2014.pdf',
    },
    {
        "key": 'kim2023pubchem',
        "text": 'Kim S., Chen J., Cheng T., et al. Nucleic Acids Res. 2023, 51, D1373-D1380. doi:10.1093/nar/gkac956',
        "bibtex": '@article{kim2023pubchem,\n  author = {Kim, S. and Chen, J. and Cheng, T. and others},\n  title = {{PubChem 2023 update}},\n  journal = {Nucleic Acids Research},\n  year = {2023},\n  volume = {51},\n  pages = {D1373--D1380},\n  doi = {10.1093/nar/gkac956}\n}',
        "doi": '10.1093/nar/gkac956',
        "url": '',
        "verified": 'pdf:3aa3b349-PubChem_2023_update.pdf',
    },
    {
        "key": 'safaee2013',
        "text": 'Safaee N., Noronha A. M., Rodionov D., Kozlov G., Wilds C. J., Sheldrick G. M., Gehring K. Angew. Chem. Int. Ed. 2013, 52, 10370-10373. doi:10.1002/anie.201303461',
        "bibtex": '@article{safaee2013,\n  author = {Safaee, N. and Noronha, A. M. and Rodionov, D. and Kozlov, G. and Wilds, C. J. and Sheldrick, G. M. and Gehring, K.},\n  title = {{Structure of the parallel duplex of poly(A) RNA: evaluation of a 50 year-old prediction}},\n  journal = {Angewandte Chemie International Edition},\n  year = {2013},\n  volume = {52},\n  pages = {10370--10373},\n  doi = {10.1002/anie.201303461}\n}',
        "doi": '10.1002/anie.201303461',
        "url": '',
        "verified": 'pdf:352ef031-Angew_Chem_Int_Ed_-_2013_-_Safaee_-_Structure_of_the_Parallel_Duplex_of_Poly_A__RNA__Evaluation_of_a_50_Year_Old_Prediction.pdf',
    },
    {
        "key": 'phillips2020namd',
        "text": (
            'Phillips J. C., Hardy D. J., Maia J. D. C., Stone J. E., Ribeiro J. V., Bernardi R. C., Buch R., '
            'Fiorin G., Hénin J., Jiang W., et al. J. Chem. Phys. 2020, 153, 044130. doi:10.1063/5.0014475'
        ),
        "bibtex": (
            '@article{phillips2020namd,\n  author = {Phillips, J. C. and Hardy, D. J. and Maia, J. D. C. and '
            'Stone, J. E. and Ribeiro, J. V. and Bernardi, R. C. and Buch, R. and Fiorin, G. and Hénin, J. and '
            'Jiang, W. and McGreevy, R. and Melo, M. C. R. and Radak, B. K. and Skeel, R. D. and Singharoy, A. and '
            'Wang, Y. and Roux, B. and Aksimentiev, A. and Luthey-Schulten, Z. and Kalé, L. V. and Schulten, K. and '
            'Chipot, C. and Tajkhorshid, E.},\n  title = {{Scalable molecular dynamics on CPU and GPU architectures '
            'with NAMD}},\n  journal = {The Journal of Chemical Physics},\n  year = {2020},\n  volume = {153},\n  '
            'number = {4},\n  pages = {044130},\n  doi = {10.1063/5.0014475}\n}'
        ),
        "doi": '10.1063/5.0014475',
        "url": '',
        "verified": 'repo:https://github.com/Colvars/colvars (src/colvarmodule_refs.h, Phillips2020, "NAMD engine")',
    },
    {
        "key": 'eastman2024openmm',
        "text": (
            'Eastman P., Galvelis R., Peláez R. P., Abreu C. R. A., Farr S. E., Gallicchio E., Gorenko A., '
            'Henry M. M., Hu F., Huang J., et al. J. Phys. Chem. B 2024, 128, 109-116. '
            'doi:10.1021/acs.jpcb.3c06662'
        ),
        "bibtex": (
            '@article{eastman2024openmm,\n  author = {Eastman, P. and Galvelis, R. and Peláez, R. P. and Abreu, '
            'C. R. A. and Farr, S. E. and Gallicchio, E. and Gorenko, A. and Henry, M. M. and Hu, F. and Huang, '
            'J. and Krämer, A. and Michel, J. and Mitchell, J. A. and Pande, V. S. and Rodrigues, J. P. G. L. M. '
            'and Rodriguez-Guerra, J. and Simmonett, A. C. and Singh, S. and Swails, J. and Turner, P. and Wang, '
            'Y. and Zhang, I. and Chodera, J. D. and De Fabritiis, G. and Markland, T. E.},\n  title = {{OpenMM 8: '
            'Molecular Dynamics Simulation with Machine Learning Potentials}},\n  journal = {The Journal of '
            'Physical Chemistry B},\n  year = {2024},\n  volume = {128},\n  number = {1},\n  pages = '
            '{109--116},\n  doi = {10.1021/acs.jpcb.3c06662}\n}'
        ),
        "doi": '10.1021/acs.jpcb.3c06662',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/acs.jpcb.3c06662 (title, authors in order, '
                     'journal, volume 128, issue 1, pages 109-116, issued 2024-01-11 in print, 2023-12-28 online); '
                     'the paper itself not read'),
    },
    {
        "key": 'shi2013amoeba',
        "text": (
            'Shi Y., Xia Z., Zhang J., Best R., Wu C., Ponder J. W., Ren P. J. Chem. Theory Comput. 2013, 9, '
            '4046-4063. doi:10.1021/ct4003702'
        ),
        "bibtex": (
            '@article{shi2013amoeba,\n  author = {Shi, Y. and Xia, Z. and Zhang, J. and Best, R. and Wu, C. and '
            'Ponder, J. W. and Ren, P.},\n  title = {{Polarizable Atomic Multipole-Based AMOEBA Force Field for '
            'Proteins}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = {2013},\n  volume = '
            '{9},\n  number = {9},\n  pages = {4046--4063},\n  doi = {10.1021/ct4003702}\n}'
        ),
        "doi": '10.1021/ct4003702',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/ct4003702 (title, authors in order, journal, '
                     'volume 9, issue 9, pages 4046-4063, issued 2013-08-14 online, 2013-09-10 in print); the paper '
                     'itself not read'),
    },
    {
        "key": 'zhang2018amoeba',
        "text": (
            'Zhang C., Lu C., Jing Z., Wu C., Piquemal J.-P., Ponder J. W., Ren P. J. Chem. Theory Comput. 2018, '
            '14, 2084-2108. doi:10.1021/acs.jctc.7b01169'
        ),
        "bibtex": (
            '@article{zhang2018amoeba,\n  author = {Zhang, C. and Lu, C. and Jing, Z. and Wu, C. and Piquemal, '
            'J.-P. and Ponder, J. W. and Ren, P.},\n  title = {{AMOEBA Polarizable Atomic Multipole Force Field '
            'for Nucleic Acids}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = {2018},\n  '
            'volume = {14},\n  number = {4},\n  pages = {2084--2108},\n  doi = {10.1021/acs.jctc.7b01169}\n}'
        ),
        "doi": '10.1021/acs.jctc.7b01169',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/acs.jctc.7b01169 (title, authors in order, '
                     'journal, volume 14, issue 4, pages 2084-2108, issued 2018-02-13 online, 2018-04-10 in print); '
                     'the paper itself not read'),
    },
    {
        "key": 'ren2003amoeba',
        "text": (
            'Ren P., Ponder J. W. J. Phys. Chem. B 2003, 107, 5933-5947. doi:10.1021/jp027815+'
        ),
        "bibtex": (
            '@article{ren2003amoeba,\n  author = {Ren, P. and Ponder, J. W.},\n  title = {{Polarizable Atomic '
            'Multipole Water Model for Molecular Mechanics Simulation}},\n  journal = {The Journal of Physical '
            'Chemistry B},\n  year = {2003},\n  volume = {107},\n  number = {24},\n  pages = {5933--5947},\n  doi = '
            '{10.1021/jp027815+}\n}'
        ),
        "doi": '10.1021/jp027815+',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/jp027815%2B (title, authors in order, journal, '
                     'volume 107, issue 24, pages 5933-5947, issued 2003-05-24 online, 2003-06-01 in print); the '
                     'paper itself not read'),
    },
    {
        "key": 'hawkins1995hct',
        "text": (
            'Hawkins G. D., Cramer C. J., Truhlar D. G. Chem. Phys. Lett. 1995, 246, 122-129. '
            'doi:10.1016/0009-2614(95)01082-K'
        ),
        "bibtex": (
            '@article{hawkins1995hct,\n  author = {Hawkins, G. D. and Cramer, C. J. and Truhlar, D. G.},\n  title = '
            '{{Pairwise Solute Descreening of Solute Charges from a Dielectric Medium}},\n  journal = {Chemical '
            'Physics Letters},\n  year = {1995},\n  volume = {246},\n  number = {1-2},\n  pages = {122--129},\n  doi = '
            '{10.1016/0009-2614(95)01082-K}\n}'
        ),
        "doi": '10.1016/0009-2614(95)01082-K',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1016/0009-2614(95)01082-K (title, authors in order, '
                     'journal, volume 246, issue 1-2, pages 122-129, issued 1995-11 in print); the paper itself not '
                     'read'),
    },
    {
        "key": 'hawkins1996hct',
        "text": (
            'Hawkins G. D., Cramer C. J., Truhlar D. G. J. Phys. Chem. 1996, 100, 19824-19839. doi:10.1021/jp961710n'
        ),
        "bibtex": (
            '@article{hawkins1996hct,\n  author = {Hawkins, G. D. and Cramer, C. J. and Truhlar, D. G.},\n  title = '
            '{{Parametrized Models of Aqueous Free Energies of Solvation Based on Pairwise Descreening of Solute '
            'Atomic Charges from a Dielectric Medium}},\n  journal = {The Journal of Physical Chemistry},\n  year = '
            '{1996},\n  volume = {100},\n  number = {51},\n  pages = {19824--19839},\n  doi = {10.1021/jp961710n}\n}'
        ),
        "doi": '10.1021/jp961710n',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/jp961710n (title, authors in order, journal, '
                     'volume 100, issue 51, pages 19824-19839, issued 1996, 1996-12-19 online); the paper itself not '
                     'read'),
    },
    {
        "key": 'onufriev2004obc',
        "text": (
            'Onufriev A., Bashford D., Case D. A. Proteins 2004, 55, 383-394. doi:10.1002/prot.20033'
        ),
        "bibtex": (
            '@article{onufriev2004obc,\n  author = {Onufriev, A. and Bashford, D. and Case, D. A.},\n  title = '
            '{{Exploring Protein Native States and Large-Scale Conformational Changes with a Modified Generalized '
            'Born Model}},\n  journal = {Proteins: Structure, Function, and Bioinformatics},\n  year = {2004},\n  '
            'volume = {55},\n  number = {2},\n  pages = {383--394},\n  doi = {10.1002/prot.20033}\n}'
        ),
        "doi": '10.1002/prot.20033',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1002/prot.20033 (title, authors in order, journal, '
                     'volume 55, issue 2, pages 383-394, issued 2004-03-05 online, 2004-05 in print); the paper itself '
                     'not read; OpenMM\'s theory guide cites it for its OBC generalized Born term'),
    },
    {
        "key": 'mongan2007gbn',
        "text": (
            'Mongan J., Simmerling C., McCammon J. A., Case D. A., Onufriev A. J. Chem. Theory Comput. 2007, 3, '
            '156-169. doi:10.1021/ct600085e'
        ),
        "bibtex": (
            '@article{mongan2007gbn,\n  author = {Mongan, J. and Simmerling, C. and McCammon, J. A. and Case, D. A. '
            'and Onufriev, A.},\n  title = {{Generalized Born Model with a Simple, Robust Molecular Volume '
            'Correction}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = {2007},\n  volume = '
            '{3},\n  number = {1},\n  pages = {156--169},\n  doi = {10.1021/ct600085e}\n}'
        ),
        "doi": '10.1021/ct600085e',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/ct600085e (title, authors in order, journal, '
                     'volume 3, issue 1, pages 156-169, issued 2006-12-08 online, 2007-01-01 in print); the paper '
                     'itself not read'),
    },
    {
        "key": 'nguyen2013gbn2',
        "text": (
            'Nguyen H., Roe D. R., Simmerling C. J. Chem. Theory Comput. 2013, 9, 2020-2034. doi:10.1021/ct3010485'
        ),
        "bibtex": (
            '@article{nguyen2013gbn2,\n  author = {Nguyen, H. and Roe, D. R. and Simmerling, C.},\n  title = '
            '{{Improved Generalized Born Solvent Model Parameters for Protein Simulations}},\n  journal = {Journal '
            'of Chemical Theory and Computation},\n  year = {2013},\n  volume = {9},\n  number = {4},\n  pages = '
            '{2020--2034},\n  doi = {10.1021/ct3010485}\n}'
        ),
        "doi": '10.1021/ct3010485',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/ct3010485 (title, authors in order, journal, '
                     'volume 9, issue 4, pages 2020-2034, issued 2013-03-29 online, 2013-04-09 in print); the paper '
                     'itself not read'),
    },
    {
        "key": 'nguyen2015gbn2na',
        "text": (
            'Nguyen H., Pérez A., Bermeo S., Simmerling C. J. Chem. Theory Comput. 2015, 11, 3714-3728. '
            'doi:10.1021/acs.jctc.5b00271'
        ),
        "bibtex": (
            '@article{nguyen2015gbn2na,\n  author = {Nguyen, H. and Pérez, A. and Bermeo, S. and Simmerling, C.},\n'
            '  title = {{Refinement of Generalized Born Implicit Solvation Parameters for Nucleic Acids and Their '
            'Complexes with Proteins}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = '
            '{2015},\n  volume = {11},\n  number = {8},\n  pages = {3714--3728},\n  doi = {10.1021/acs.jctc.5b00271}\n}'
        ),
        "doi": '10.1021/acs.jctc.5b00271',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/acs.jctc.5b00271 (title, authors in order, '
                     'journal, volume 11, issue 8, pages 3714-3728, issued 2015-07-23 online, 2015-08-11 in print); its '
                     'PubMed Central copy (PMC4805114) read for the radii sets (mbondi3, and mbondi2 equivalent for '
                     'nucleic acids)'),
    },
    {
        "key": 'schaefer1998ace',
        "text": (
            'Schaefer M., Bartels C., Karplus M. J. Mol. Biol. 1998, 284, 835-848. doi:10.1006/jmbi.1998.2172'
        ),
        "bibtex": (
            '@article{schaefer1998ace,\n  author = {Schaefer, M. and Bartels, C. and Karplus, M.},\n  title = '
            '{{Solution Conformations and Thermodynamics of Structured Peptides: Molecular Dynamics Simulation with '
            'an Implicit Solvation Model}},\n  journal = {Journal of Molecular Biology},\n  year = {1998},\n  volume '
            '= {284},\n  number = {3},\n  pages = {835--848},\n  doi = {10.1006/jmbi.1998.2172}\n}'
        ),
        "doi": '10.1006/jmbi.1998.2172',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1006/jmbi.1998.2172 (title, authors in order, '
                     'journal, volume 284, issue 3, pages 835-848, issued 1998-12 in print); the paper itself not '
                     'read; OpenMM\'s theory guide (docs.openmm.org, standard forces, GBSAOBCForce) cites it for its '
                     'surface-area term'),
    },
    {
        "key": 'schnieders2007gk',
        "text": (
            'Schnieders M. J., Ponder J. W. J. Chem. Theory Comput. 2007, 3, 2083-2097. doi:10.1021/ct7001336'
        ),
        "bibtex": (
            '@article{schnieders2007gk,\n  author = {Schnieders, M. J. and Ponder, J. W.},\n  title = {{Polarizable '
            'Atomic Multipole Solutes in a Generalized Kirkwood Continuum}},\n  journal = {Journal of Chemical '
            'Theory and Computation},\n  year = {2007},\n  volume = {3},\n  number = {6},\n  pages = '
            '{2083--2097},\n  doi = {10.1021/ct7001336}\n}'
        ),
        "doi": '10.1021/ct7001336',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/ct7001336 (title, authors in order, journal, '
                     'volume 3, issue 6, pages 2083-2097, issued 2007-10-18 online, 2007-11-01 in print); the paper '
                     'itself not read'),
    },
    {
        "key": 'corrigan2021gk',
        "text": (
            'Corrigan R. A., Qi G., Thiel A. C., Lynn J. R., Walker B. D., Casavant T. L., Lagardere L., Piquemal '
            'J.-P., Ponder J. W., Ren P., Schnieders M. J. J. Chem. Theory Comput. 2021, 17, 2323-2341. '
            'doi:10.1021/acs.jctc.0c01286'
        ),
        "bibtex": (
            '@article{corrigan2021gk,\n  author = {Corrigan, R. A. and Qi, G. and Thiel, A. C. and Lynn, J. R. and '
            'Walker, B. D. and Casavant, T. L. and Lagardere, L. and Piquemal, J.-P. and Ponder, J. W. and Ren, P. '
            'and Schnieders, M. J.},\n  title = {{Implicit Solvents for the Polarizable Atomic Multipole AMOEBA Force '
            'Field}},\n  journal = {Journal of Chemical Theory and Computation},\n  year = {2021},\n  volume = '
            '{17},\n  number = {4},\n  pages = {2323--2341},\n  doi = {10.1021/acs.jctc.0c01286}\n}'
        ),
        "doi": '10.1021/acs.jctc.0c01286',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/acs.jctc.0c01286 (title, authors in order, '
                     'journal, volume 17, issue 4, pages 2323-2341, issued 2021-03-26 online, 2021-04-13 in print); the '
                     'paper itself not read; OpenMM\'s amoeba2018_gk.xml names it as its reference'),
    },
    {
        "key": 'laury2015amoeba',
        "text": (
            'Laury M. L., Wang L.-P., Pande V. S., Head-Gordon T., Ponder J. W. J. Phys. Chem. B 2015, 119, '
            '9423-9437. doi:10.1021/jp510896n'
        ),
        "bibtex": (
            '@article{laury2015amoeba,\n  author = {Laury, M. L. and Wang, L.-P. and Pande, V. S. and Head-Gordon, '
            'T. and Ponder, J. W.},\n  title = {{Revised Parameters for the AMOEBA Polarizable Atomic Multipole '
            'Water Model}},\n  journal = {The Journal of Physical Chemistry B},\n  year = {2015},\n  volume = '
            '{119},\n  number = {29},\n  pages = {9423--9437},\n  doi = {10.1021/jp510896n}\n}'
        ),
        "doi": '10.1021/jp510896n',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/jp510896n (title, authors in order, journal, '
                     'volume 119, issue 29, pages 9423-9437, issued 2015-02-26 online, 2015-07-23 in print); '
                     'pdf:Laury et al. 2015 (the article: title, authors, journal, volume 119, pages 9423-9437, '
                     'doi:10.1021/jp510896n; Table 1 checked against the OpenMM step\'s AMOEBA14 parameters, '
                     'tests/test_openmm_amoeba.py)'),
    },
    {
        "key": 'trabuco2008mdff',
        "text": (
            'Trabuco L. G., Villa E., Mitra K., Frank J., Schulten K. Structure 2008, 16, 673-683. '
            'doi:10.1016/j.str.2008.03.005'
        ),
        "bibtex": (
            '@article{trabuco2008mdff,\n  author = {Trabuco, L. G. and Villa, E. and Mitra, K. and Frank, J. and '
            'Schulten, K.},\n  title = {{Flexible fitting of atomic structures into electron microscopy maps using '
            'molecular dynamics}},\n  journal = {Structure},\n  year = {2008},\n  volume = {16},\n  '
            'pages = {673--683},\n  doi = {10.1016/j.str.2008.03.005}\n}'
        ),
        "doi": '10.1016/j.str.2008.03.005',
        "url": '',
        "verified": (
            'pdf:452b6414-Flexible_fitting_of_atomic_structures_into_electron_microscopy_maps_using_molecular_'
            'dynamics.pdf (authors, title, journal, volume, pages, May 2008, DOI on the first page)'
        ),
    },
    {
        "key": 'meng2023chimerax',
        "text": (
            'Meng E. C., Goddard T. D., Pettersen E. F., Couch G. S., Pearson Z. J., Morris J. H., Ferrin '
            'T. E. Protein Sci. 2023, 32, e4792. doi:10.1002/pro.4792'
        ),
        "bibtex": (
            '@article{meng2023chimerax,\n  author = {Meng, E. C. and Goddard, T. D. and Pettersen, E. F. '
            'and Couch, G. S. and Pearson, Z. J. and Morris, J. H. and Ferrin, T. E.},\n  title = {{UCSF '
            'ChimeraX: Tools for structure building and analysis}},\n  journal = {Protein Science},\n  '
            'year = {2023},\n  volume = {32},\n  number = {11},\n  pages = {e4792},\n  doi = '
            '{10.1002/pro.4792}\n}'
        ),
        "doi": '10.1002/pro.4792',
        "url": '',
        "verified": (
            'repo:https://github.com/RBVI/ChimeraX/blob/develop/docs/credits.html (authors, title, Protein '
            'Sci. 2023 Nov;32(11):e4792, the first of the references it asks for); doi from memory'
        ),
    },
    {
        "key": 'pettersen2021chimerax',
        "text": (
            'Pettersen E. F., Goddard T. D., Huang C. C., Meng E. C., Couch G. S., Croll T. I., Morris J. '
            'H., Ferrin T. E. Protein Sci. 2021, 30, 70-82. doi:10.1002/pro.3943'
        ),
        "bibtex": (
            '@article{pettersen2021chimerax,\n  author = {Pettersen, E. F. and Goddard, T. D. and Huang, '
            'C. C. and Meng, E. C. and Couch, G. S. and Croll, T. I. and Morris, J. H. and Ferrin, T. '
            'E.},\n  title = {{UCSF ChimeraX: Structure visualization for researchers, educators, and '
            'developers}},\n  journal = {Protein Science},\n  year = {2021},\n  volume = {30},\n  number = '
            '{1},\n  pages = {70--82},\n  doi = {10.1002/pro.3943}\n}'
        ),
        "doi": '10.1002/pro.3943',
        "url": '',
        "verified": (
            'repo:https://github.com/RBVI/ChimeraX/blob/develop/docs/credits.html (authors, title, Protein '
            'Sci. 2021 Jan;30(1):70-82); repo:https://github.com/RBVI/ChimeraX/blob/develop/CITATION.cff '
            '(doi)'
        ),
    },
    {
        "key": 'pintilie2020qscore',
        "text": (
            'Pintilie G., Zhang K., Su Z., Li S., Schmid M. F., Chiu W. Nat. Methods 2020, 17, 328-334. '
            'doi:10.1038/s41592-020-0731-1'
        ),
        "bibtex": (
            '@article{pintilie2020qscore,\n  author = {Pintilie, G. and Zhang, K. and Su, Z. and Li, S. '
            'and Schmid, M. F. and Chiu, W.},\n  title = {{Measurement of atom resolvability in cryo-EM '
            'maps with Q-scores}},\n  journal = {Nature Methods},\n  year = {2020},\n  volume = {17},\n  '
            'number = {3},\n  pages = {328--334},\n  doi = {10.1038/s41592-020-0731-1}\n}'
        ),
        "doi": '10.1038/s41592-020-0731-1',
        "url": '',
        "verified": (
            'repo:https://github.com/gregdp/mapq (README: title, 2020, Nature Methods, article '
            's41592-020-0731-1); repo:https://github.com/tristanic/chimerax-qscore (README: the same '
            'article); authors, volume, issue and pages from memory, not checked against the article'
        ),
    },
    {
        "key": 'klosterman1999',
        "text": (
            'Klosterman P. S., Shah S. A., Steitz T. A. Biochemistry 1999, 38, 14784-14792. doi:10.1021/bi991'
            '2793'
        ),
        "bibtex": (
            '@article{klosterman1999,\n  author = {Klosterman, P. S. and Shah, S. A. and Steitz, T. A.},\n  t'
            'itle = {{Crystal structures of two plasmid copy control related RNA duplexes: An 18 base pair du'
            'plex at 1.20 A resolution and a 19 base pair duplex at 1.55 A resolution}},\n  journal = {Bioche'
            'mistry},\n  year = {1999},\n  volume = {38},\n  pages = {14784--14792},\n  doi = {10.1021/bi9912'
            '793}\n}'
        ),
        "doi": '10.1021/bi9912793',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/1QCU (primary citation of PDB 1QCU)',
    },
    {
        "key": 'foerster2008',
        "text": (
            'Foerster C., Mankowska M., Fuerste J. P., Perbandt M., Betzel C., Erdmann V. A. Biochem. Biophys'
            '. Res. Commun. 2008, 368, 996. doi:10.1016/j.bbrc.2008.01.175'
        ),
        "bibtex": (
            '@article{foerster2008,\n  author = {Foerster, C. and Mankowska, M. and Fuerste, J. P. and Perban'
            'dt, M. and Betzel, C. and Erdmann, V. A.},\n  title = {{Crystal Structure of a Human tRNA(Gly) M'
            'icrohelix at 1.2 A Resolution}},\n  journal = {Biochemical and Biophysical Research Communicatio'
            'ns},\n  year = {2008},\n  volume = {368},\n  pages = {996},\n  doi = {10.1016/j.bbrc.2008.01.175'
            '}\n}'
        ),
        "doi": '10.1016/j.bbrc.2008.01.175',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/2V7R (primary citation of PDB 2V7R; title casing of the record put right)',
    },
    {
        "key": 'eichert2009a',
        "text": (
            'Eichert A., Perbandt M., Schreiber A., Fuerste J. P., Betzel C., Erdmann V. A., Foerster C. Bioc'
            'hem. Biophys. Res. Commun. 2009, 380, 503. doi:10.1016/j.bbrc.2009.01.127'
        ),
        "bibtex": (
            '@article{eichert2009a,\n  author = {Eichert, A. and Perbandt, M. and Schreiber, A. and Fuerste, '
            'J. P. and Betzel, C. and Erdmann, V. A. and Foerster, C.},\n  title = {{Crystal Structure of the'
            ' Human tRNA(Gly) Microhelix Isoacceptor G9990 at 1.18 A Resolution}},\n  journal = {Biochemical '
            'and Biophysical Research Communications},\n  year = {2009},\n  volume = {380},\n  pages = {503},'
            '\n  doi = {10.1016/j.bbrc.2009.01.127}\n}'
        ),
        "doi": '10.1016/j.bbrc.2009.01.127',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/2VUQ (primary citation of PDB 2VUQ; title casing of the record put right)',
    },
    {
        "key": 'eichert2009b',
        "text": (
            'Eichert A., Furste J. P., Schreiber A., Perbandt M., Betzel C., Erdmann V. A., Forster C. Bioche'
            'm. Biophys. Res. Commun. 2009, 386, 368-373. doi:10.1016/j.bbrc.2009.06.048'
        ),
        "bibtex": (
            '@article{eichert2009b,\n  author = {Eichert, A. and Furste, J. P. and Schreiber, A. and Perbandt'
            ', M. and Betzel, C. and Erdmann, V. A. and Forster, C.},\n  title = {{The 1.2 A crystal structur'
            'e of an E. coli tRNA(Ser) acceptor stem microhelix reveals two magnesium binding sites}},\n  jou'
            'rnal = {Biochemical and Biophysical Research Communications},\n  year = {2009},\n  volume = {386'
            '},\n  pages = {368--373},\n  doi = {10.1016/j.bbrc.2009.06.048}\n}'
        ),
        "doi": '10.1016/j.bbrc.2009.06.048',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/3GVN (primary citation of PDB 3GVN; title casing of the record put right)',
    },
    {
        "key": 'kiliszek2010',
        "text": (
            'Kiliszek A., Kierzek R., Krzyzosiak W. J., Rypniewski W. Nucleic Acids Res. 2010, 38, 8370-8376.'
            ' doi:10.1093/nar/gkq700'
        ),
        "bibtex": (
            '@article{kiliszek2010,\n  author = {Kiliszek, A. and Kierzek, R. and Krzyzosiak, W. J. and Rypni'
            'ewski, W.},\n  title = {{Atomic resolution structure of CAG RNA repeats: structural insights and'
            ' implications for the trinucleotide repeat expansion diseases}},\n  journal = {Nucleic Acids Res'
            'earch},\n  year = {2010},\n  volume = {38},\n  pages = {8370--8376},\n  doi = {10.1093/nar/gkq70'
            '0}\n}'
        ),
        "doi": '10.1093/nar/gkq700',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/3NJ6 (primary citation of PDB 3NJ6)',
    },
    {
        "key": 'mueller1999',
        "text": (
            'Mueller U., Schubel H., Sprinzl M., Heinemann U. RNA 1999, 5, 670-677. doi:10.1017/S135583829998'
            '2304'
        ),
        "bibtex": (
            '@article{mueller1999,\n  author = {Mueller, U. and Schubel, H. and Sprinzl, M. and Heinemann, U.'
            '},\n  title = {{Crystal structure of acceptor stem of tRNA(Ala) from Escherichia coli shows uniq'
            'ue G.U wobble base pair at 1.16 A resolution}},\n  journal = {RNA},\n  year = {1999},\n  volume '
            '= {5},\n  pages = {670--677},\n  doi = {10.1017/S1355838299982304}\n}'
        ),
        "doi": '10.1017/S1355838299982304',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/434D (primary citation of PDB 434D)',
    },
    {
        "key": 'kondo2015',
        "text": (
            'Kondo J., Tada Y., Dairaku T., Saneyoshi H., Okamoto I., Tanaka Y., Ono A. Angew. Chem. Int. Ed.'
            ' 2015, 54, 13323-13326. doi:10.1002/anie.201507894'
        ),
        "bibtex": (
            '@article{kondo2015,\n  author = {Kondo, J. and Tada, Y. and Dairaku, T. and Saneyoshi, H. and Ok'
            'amoto, I. and Tanaka, Y. and Ono, A.},\n  title = {{High-Resolution Crystal Structure of a Silve'
            'r(I)-RNA Hybrid Duplex Containing Watson-Crick-like C-Ag(I)-C Metallo-Base Pairs}},\n  journal ='
            ' {Angewandte Chemie International Edition},\n  year = {2015},\n  volume = {54},\n  pages = {1332'
            '3--13326},\n  doi = {10.1002/anie.201507894}\n}'
        ),
        "doi": '10.1002/anie.201507894',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/5AY3 (primary citation of PDB 5AY3; title casing of the record put right)',
    },
    {
        "key": 'mooers2016',
        "text": (
            'Mooers B. H. Acta Crystallogr. D Struct. Biol. 2016, 72, 477-487. doi:10.1107/S2059798316001224'
        ),
        "bibtex": (
            '@article{mooers2016,\n  author = {Mooers, B. H.},\n  title = {{Direct-methods structure determin'
            'ation of a trypanosome RNA-editing substrate fragment with translational pseudosymmetry}},\n  jo'
            'urnal = {Acta Crystallographica Section D: Structural Biology},\n  year = {2016},\n  volume = {7'
            '2},\n  pages = {477--487},\n  doi = {10.1107/S2059798316001224}\n}'
        ),
        "doi": '10.1107/S2059798316001224',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/5DA6 (primary citation of PDB 5DA6)',
    },
    {
        "key": 'gasser2020',
        "text": (
            'Gasser C., Delazer I., Neuner E., Pascher K., Brillet K., Klotz S., Trixl L., Himmelstoss M., En'
            'nifar E., Rieder D., Lusser A., Micura R. Angew. Chem. Int. Ed. 2020, 59, 6881-6886. doi:10.1002'
            '/anie.201916272'
        ),
        "bibtex": (
            '@article{gasser2020,\n  author = {Gasser, C. and Delazer, I. and Neuner, E. and Pascher, K. and '
            'Brillet, K. and Klotz, S. and Trixl, L. and Himmelstoss, M. and Ennifar, E. and Rieder, D. and L'
            'usser, A. and Micura, R.},\n  title = {{Thioguanosine Conversion Enables mRNA-Lifetime Evaluatio'
            'n by RNA Sequencing Using Double Metabolic Labeling (TUC-seq DUAL)}},\n  journal = {Angewandte C'
            'hemie International Edition},\n  year = {2020},\n  volume = {59},\n  pages = {6881--6886},\n  do'
            'i = {10.1002/anie.201916272}\n}'
        ),
        "doi": '10.1002/anie.201916272',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/6XUR (primary citation of PDB 6XUR)',
    },
    {
        "key": 'mair2022',
        "text": (
            'Mair S., Erharter K., Renard E., Brillet K., Brunner M., Lusser A., Kreutz C., Ennifar E., Micur'
            'a R. Nucleic Acids Res. 2022, 50, 6038-6051. doi:10.1093/nar/gkac477'
        ),
        "bibtex": (
            '@article{mair2022,\n  author = {Mair, S. and Erharter, K. and Renard, E. and Brillet, K. and Bru'
            'nner, M. and Lusser, A. and Kreutz, C. and Ennifar, E. and Micura, R.},\n  title = {{Towards a c'
            'omprehensive understanding of RNA deamination: synthesis and properties of xanthosine-modified R'
            'NA}},\n  journal = {Nucleic Acids Research},\n  year = {2022},\n  volume = {50},\n  pages = {603'
            '8--6051},\n  doi = {10.1093/nar/gkac477}\n}'
        ),
        "doi": '10.1093/nar/gkac477',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/7QUA (primary citation of PDB 7QUA)',
    },
    {
        "key": 'nievergelt2024',
        "text": (
            'Nievergelt P., Berliat F., McAuley K. E., Dorgan C. R., van Well R. M., Thorn A., Spingler B. Ch'
            'emMedChem 2024, 19, e202300600. doi:10.1002/cmdc.202300600'
        ),
        "bibtex": (
            '@article{nievergelt2024,\n  author = {Nievergelt, P. and Berliat, F. and McAuley, K. E. and Dorg'
            'an, C. R. and van Well, R. M. and Thorn, A. and Spingler, B.},\n  title = {{RNA oligomers at ato'
            'mic resolution containing 1-methylpseudouridine, an essential building block of mRNA vaccines}},'
            '\n  journal = {ChemMedChem},\n  year = {2024},\n  volume = {19},\n  pages = {e202300600},\n  doi'
            ' = {10.1002/cmdc.202300600}\n}'
        ),
        "doi": '10.1002/cmdc.202300600',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/8PFQ (primary citation of PDB 8PFQ)',
    },
    {
        "key": 'blaszczyk2024',
        "text": (
            'Blaszczyk L., Ryczek M., Das B., Mateja-Pluta M., Bejger M., Sliwiak J., Nakatani K., Kiliszek A'
            '. Nucleic Acids Res. 2024, 52, 6707-6717. doi:10.1093/nar/gkae376'
        ),
        "bibtex": (
            '@article{blaszczyk2024,\n  author = {Blaszczyk, L. and Ryczek, M. and Das, B. and Mateja-Pluta, '
            'M. and Bejger, M. and Sliwiak, J. and Nakatani, K. and Kiliszek, A.},\n  title = {{Antisense RNA'
            ' C9orf72 hexanucleotide repeat associated with amyotrophic lateral sclerosis and frontotemporal '
            'dementia forms a triplex-like structure and binds small synthetic ligand}},\n  journal = {Nuclei'
            'c Acids Research},\n  year = {2024},\n  volume = {52},\n  pages = {6707--6717},\n  doi = {10.109'
            '3/nar/gkae376}\n}'
        ),
        "doi": '10.1093/nar/gkae376',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/9EN6 (primary citation of PDB 9EN6)',
    },
    {
        "key": 'madaoui2026',
        "text": (
            'Madaoui M., Kundu J., Datta D., Harp J. M., Egli M., Manoharan M. Org. Lett. 2026, 28, 9133-9138'
            '. doi:10.1021/acs.orglett.6c01203'
        ),
        "bibtex": (
            '@article{madaoui2026,\n  author = {Madaoui, M. and Kundu, J. and Datta, D. and Harp, J. M. and E'
            'gli, M. and Manoharan, M.},\n  title = {{A Postsynthetic Strategy for Oligonucleotides Containin'
            'g 2-Fluoro-adenine and Isoguanine Nucleobases}},\n  journal = {Organic Letters},\n  year = {2026'
            '},\n  volume = {28},\n  pages = {9133--9138},\n  doi = {10.1021/acs.orglett.6c01203}\n}'
        ),
        "doi": '10.1021/acs.orglett.6c01203',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/9YDI (primary citation of PDB 9YDI)',
    },
    {
        "key": 'mittonfry2010',
        "text": (
            'Mitton-Fry R. M., DeGregorio S. J., Wang J., Steitz T. A., Steitz J. A. Science 2010, 330, 1244-'
            '1247. doi:10.1126/science.1195858'
        ),
        "bibtex": (
            '@article{mittonfry2010,\n  author = {Mitton-Fry, R. M. and DeGregorio, S. J. and Wang, J. and St'
            'eitz, T. A. and Steitz, J. A.},\n  title = {{Poly(A) tail recognition by a viral RNA element thr'
            'ough assembly of a triple helix}},\n  journal = {Science},\n  year = {2010},\n  volume = {330},\\'
            'n  pages = {1244--1247},\n  doi = {10.1126/science.1195858}\n}'
        ),
        "doi": '10.1126/science.1195858',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/3P22 (primary citation of PDB 3P22)',
    },
    {
        "key": 'brown2014',
        "text": (
            'Brown J. A., Bulkley D., Wang J., Valenstein M. L., Yario T. A., Steitz T. A., Steitz J. A. Nat.'
            ' Struct. Mol. Biol. 2014, 21, 633-640. doi:10.1038/nsmb.2844'
        ),
        "bibtex": (
            '@article{brown2014,\n  author = {Brown, J. A. and Bulkley, D. and Wang, J. and Valenstein, M. L.'
            ' and Yario, T. A. and Steitz, T. A. and Steitz, J. A.},\n  title = {{Structural insights into th'
            'e stabilization of MALAT1 noncoding RNA by a bipartite triple helix}},\n  journal = {Nature Stru'
            'ctural & Molecular Biology},\n  year = {2014},\n  volume = {21},\n  pages = {633--640},\n  doi ='
            ' {10.1038/nsmb.2844}\n}'
        ),
        "doi": '10.1038/nsmb.2844',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/4PLX (primary citation of PDB 4PLX)',
    },
    {
        "key": 'ruszkowska2020',
        "text": (
            'Ruszkowska A., Ruszkowski M., Hulewicz J. P., Dauter Z., Brown J. A. Nucleic Acids Res. 2020, 48'
            ', 3304-3314. doi:10.1093/nar/gkz1222'
        ),
        "bibtex": (
            '@article{ruszkowska2020,\n  author = {Ruszkowska, A. and Ruszkowski, M. and Hulewicz, J. P. and '
            'Dauter, Z. and Brown, J. A.},\n  title = {{Molecular structure of a U·A-U-rich RNA triple helix '
            'with 11 consecutive base triples}},\n  journal = {Nucleic Acids Research},\n  year = {2020},\n  '
            'volume = {48},\n  pages = {3304--3314},\n  doi = {10.1093/nar/gkz1222}\n}'
        ),
        "doi": '10.1093/nar/gkz1222',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/6SVS (primary citation of PDB 6SVS; title casing of the record put right)',
    },
    {
        "key": 'torabi2021',
        "text": (
            'Torabi S. F., Vaidya A. T., Tycowski K. T., DeGregorio S. J., Wang J., Shu M. D., Steitz T. A., '
            'Steitz J. A. Science 2021, 371. doi:10.1126/science.abe6523'
        ),
        "bibtex": (
            '@article{torabi2021,\n  author = {Torabi, S. F. and Vaidya, A. T. and Tycowski, K. T. and DeGreg'
            'orio, S. J. and Wang, J. and Shu, M. D. and Steitz, T. A. and Steitz, J. A.},\n  title = {{RNA s'
            'tabilization by a poly(A) tail 3\'-end binding pocket and other modes of poly(A)-RNA interaction}'
            '},\n  journal = {Science},\n  year = {2021},\n  volume = {371},\n  doi = {10.1126/science.abe652'
            '3}\n}'
        ),
        "doi": '10.1126/science.abe6523',
        "url": '',
        "verified": 'web:https://data.rcsb.org/rest/v1/core/entry/7JNH (primary citation of PDB 7JNH)',
    },
    {
        "key": 'essex2026',
        "text": (
            'Essex J., Jia X., Zhang J., Szostak J. W. Effects of Chemically Activated L-Nucleotides on Nonenzymatic '
            'RNA Copying. J. Am. Chem. Soc. 2026, 148 (46), 50367-50374. doi:10.1021/jacs.6c14723'
        ),
        "bibtex": (
            '@article{essex2026,\n  author = {Essex, Jahmyl and Jia, Xiwen and Zhang, Jian and Szostak, Jack W.},\n  '
            'title = {{Effects of Chemically Activated L-Nucleotides on Nonenzymatic RNA Copying}},\n  journal = '
            '{Journal of the American Chemical Society},\n  year = {2026},\n  volume = {148},\n  number = {46},\n  '
            'pages = {50367--50374},\n  doi = {10.1021/jacs.6c14723}\n}'
        ),
        "doi": '10.1021/jacs.6c14723',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1021/jacs.6c14723 (title, authors, journal, volume, '
                     'issue, pages, year); the primary citation of PDB 36LL'),
    },
    {
        "key": 'berman2000pdb',
        "text": (
            'Berman H. M., Westbrook J., Feng Z., Gilliland G., Bhat T. N., Weissig H., Shindyalov I. N., Bourne '
            'P. E. Nucleic Acids Res. 2000, 28, 235-242. doi:10.1093/nar/28.1.235'
        ),
        "bibtex": (
            '@article{berman2000pdb,\n  author = {Berman, H. M. and Westbrook, J. and Feng, Z. and Gilliland, G. '
            'and Bhat, T. N. and Weissig, H. and Shindyalov, I. N. and Bourne, P. E.},\n  title = {{The Protein '
            'Data Bank}},\n  journal = {Nucleic Acids Research},\n  year = {2000},\n  volume = {28},\n  number = '
            '{1},\n  pages = {235--242},\n  doi = {10.1093/nar/28.1.235}\n}'
        ),
        "doi": '10.1093/nar/28.1.235',
        "url": '',
        "verified": ('crossref:https://api.crossref.org/works/10.1093/nar/28.1.235 (title, journal, volume, issue, '
                     'pages, year; Crossref lists the first author only, the others from memory)'),
    },
]

RESOURCE_DATA = [
    {
        "id": 'mdanalysis',
        "name": 'MDAnalysis',
        "keys": ['michaudagrawal2011', 'gowers2016'],
        "note": 'The MDAnalysis project asks for both papers.',
    },
    {
        "id": 'numpy',
        "name": 'NumPy',
        "keys": ['harris2020'],
        "note": '',
    },
    {
        "id": 'scipy',
        "name": 'SciPy',
        "keys": ['virtanen2020'],
        "note": '',
    },
    {
        "id": 'matplotlib',
        "name": 'Matplotlib',
        "keys": ['hunter2007'],
        "note": '',
    },
    {
        "id": 'cpptraj',
        "name": 'CPPTRAJ',
        "keys": ['roe2013'],
        "note": '',
    },
    {
        "id": 'ffmpeg',
        "name": 'FFmpeg',
        "keys": ['ffmpeg'],
        "note": 'No paper; cite the project website.',
    },
    {
        "id": 'vtk',
        "name": 'VTK',
        "keys": ['schroeder2006'],
        "note": "Citation requested in VTK's documentation (about.md, 'Citing').",
    },
    {
        "id": 'ambertools',
        "name": 'AmberTools',
        "keys": ['case2023'],
        "note": '',
    },
    {
        "id": 'parmed',
        "name": 'ParmEd',
        "keys": ['shirts2017'],
        "note": 'The ParmEd README names this paper (doi 10.1007/s10822-016-9977-1).',
    },
    {
        "id": 'sander',
        "name": 'sander (AmberTools)',
        "keys": ['case2023'],
        "note": (
            'sander ships with AmberTools; cite the AmberTools paper (the Amber manual also asks for the '
            'Amber reference of the release used).'
        ),
    },
    {
        "id": 'pmemd',
        "name": 'pmemd (Amber)',
        "keys": ['salomonferrer2013', 'goetz2012'],
        "note": (
            'Salomon-Ferrer 2013 covers pmemd(.cuda) with explicit solvent PME; Götz 2012 is the GPU '
            'generalized-Born paper and is listed because pmemd.cuda builds on it. Also cite the Amber '
            'release used.'
        ),
    },
    {
        "id": 'ol3',
        "name": 'OL3 RNA force field',
        "keys": ['cornell1995', 'wang2000', 'perez2007', 'zgarbova2011'],
        "note": 'ff99 (Cornell 1995 + Wang 2000) with the bsc0 and chiOL3 corrections.',
    },
    {
        "id": 'dna_ol15',
        "name": 'OL15 DNA force field',
        "keys": ['cornell1995', 'wang2000', 'perez2007', 'zgarbova2015'],
        "note": 'ff99 + bsc0 with the epsilon/zeta OL1, chiOL4 and beta OL1 refinements (leaprc.DNA.OL15).',
    },
    {
        "id": 'dna_ol21',
        "name": 'OL21 DNA force field',
        "keys": ['cornell1995', 'wang2000', 'perez2007', 'zgarbova2015', 'zgarbova2021'],
        "note": 'OL15 with the alpha/gamma OL21 refinement (leaprc.DNA.OL21).',
    },
    {
        "id": 'dna_ol24',
        "name": 'OL24 DNA force field',
        "keys": ['cornell1995', 'wang2000', 'perez2007', 'zgarbova2015', 'zgarbova2021', 'zgarbova2025'],
        "note": 'OL21 with refined delta and deoxyribose tau1 torsions and chiOL3 (leaprc.DNA.OL24).',
    },
    {
        "id": 'cp',
        "name": 'Steinbrecher-Latzer-Case phosphate parameters',
        "keys": ['steinbrecher2012'],
        "note": '',
    },
    {
        "id": 'ljbb',
        "name": 'Bergonzo-Cheatham LJ backbone modification',
        "keys": ['bergonzo2015'],
        "note": 'Used on top of OL3.',
    },
    {
        "id": 'roc',
        "name": 'ROC-RNA force field',
        "keys": ['aytenfisu2017'],
        "note": '',
    },
    {
        "id": 'yil',
        "name": 'Yildirim chi torsion parameters',
        "keys": ['yildirim2010'],
        "note": '',
    },
    {
        "id": 'shaw',
        "name": 'DESRES RNA force field',
        "keys": ['tan2018'],
        "note": '',
    },
    {
        "id": 'nbfix19',
        "name": 'gHBfix19 / NBfix modifications',
        "keys": ['mlynsky2026', 'kuhrova2019'],
        "note": (
            'The pair values are those of Mlýnský et al. 2026 (docs/NBFIX19.md); gHBfix19, which they '
            'replace, is from Kührová et al. 2019 (correction: J. Chem. Theory Comput. 2020, 16, 818-819).'
        ),
    },
    {
        "id": 'bph0',
        "name": '0BPh base-phosphate adjustment',
        "keys": ['mlynsky2023'],
        "note": 'Used on top of OL3.',
    },
    {
        "id": 'hmr',
        "name": 'Hydrogen mass repartitioning',
        "keys": ['hopkins2015'],
        "note": '',
    },
    {
        "id": 'water_tip3p',
        "name": 'TIP3P water',
        "keys": ['jorgensen1983'],
        "note": '',
    },
    {
        "id": 'water_spce',
        "name": 'SPC/E water',
        "keys": ['berendsen1987'],
        "note": '',
    },
    {
        "id": 'water_opc',
        "name": 'OPC water',
        "keys": ['izadi2014'],
        "note": '',
    },
    {
        "id": 'water_opc3',
        "name": 'OPC3 water',
        "keys": ['izadi2016'],
        "note": '',
    },
    {
        "id": 'water_tip4pew',
        "name": 'TIP4P-Ew water',
        "keys": ['horn2004'],
        "note": '',
    },
    {
        "id": 'water_fb3',
        "name": 'TIP3P-FB water',
        "keys": ['wang2014'],
        "note": '',
    },
    {
        "id": 'water_tip4pd',
        "name": 'TIP4P-D water',
        "keys": ['piana2015'],
        "note": '',
    },
    {
        "id": 'water_tip4p2005',
        "name": 'TIP4P/2005 water',
        "keys": ['abascal2005'],
        "note": '',
    },
    {
        "id": 'ions_jc',
        "name": 'Joung-Cheatham monovalent ions',
        "keys": ['joung2008'],
        "note": '',
    },
    {
        "id": 'ions_charmm22',
        "name": 'CHARMM22 ions (Na⁺, K⁺, Cl⁻, Mg²⁺) of TIP4P-D',
        "keys": ['beglov1994'],
        "note": 'leaprc.water.tip4pd loads frcmod.ions_charmm22 (AmberTools 26).',
    },
    {
        "id": 'ions_lm126',
        "name": 'Li-Merz 12-6 divalent ions',
        "keys": ['li2013'],
        "note": '',
    },
    {
        "id": 'generic_lj',
        "name": 'Generic Lennard-Jones table of the energy analysis (Amber atom types and ions)',
        "keys": ['cornell1995', 'wang2000', 'joung2008', 'li2013'],
        "note": 'topologies without atom types; docs/GENERIC_LJ.md',
    },
    {
        "id": 'ions_lm1264',
        "name": 'Li-Merz 12-6-4 ions',
        "keys": ['li2014'],
        "note": '',
    },
    {
        "id": 'mg_micro_tip3p',
        "name": 'microMg (TIP3P)',
        "keys": ['grotz2021'],
        "note": '',
    },
    {
        "id": 'mg_nano_tip3p',
        "name": 'nanoMg (TIP3P)',
        "keys": ['grotz2021'],
        "note": '',
    },
    {
        "id": 'mg_tip4p_family',
        "name": 'Grotz-Schwierz Mg2+ (SPC/E, TIP3P-FB, TIP4P/2005, TIP4P-Ew, TIP4P-D)',
        "keys": ['grotz2022'],
        "note": '',
    },
    {
        "id": 'mg_opc',
        "name": 'Grotz-Schwierz Mg2+ (OPC)',
        "keys": ['grotz2022b', 'grotz2022'],
        "note": 'The OPC parameters were transferred from the SPC/E set of the 2022 JCTC paper.',
    },
    {
        "id": 'lrna',
        "name": 'L-RNA corrections (lrna-amber)',
        "keys": ['dudek2017'],
        "note": '',
    },
    {
        "id": 'rosetta',
        "name": 'Rosetta',
        "keys": ['leman2020'],
        "note": '',
    },
    {
        "id": 'farfar2',
        "name": 'FARFAR2',
        "keys": ['watkins2020'],
        "note": '',
    },
    {
        "id": 'dssr',
        "name": 'DSSR (x3dna-dssr)',
        "keys": ['lu2015'],
        "note": '',
    },
    {
        "id": 'simrna',
        "name": 'SimRNA',
        "keys": ['boniecki2016'],
        "note": '',
    },
    {
        "id": 'rnamake',
        "name": 'RNAMake',
        "keys": ['yesselman2019'],
        "note": '',
    },
    {
        "id": 'vmd',
        "name": 'VMD',
        "keys": ['humphrey1996'],
        "note": '',
    },
    {
        "id": 'tachyon',
        "name": 'Tachyon ray tracer',
        "keys": ['stone1998'],
        "note": 'Citation requested by VMD when Tachyon renders images.',
    },
    {
        "id": 'gromacs',
        "name": 'GROMACS',
        "keys": ['abraham2015'],
        "note": '',
    },
    {
        "id": 'acpype',
        "name": 'ACPYPE',
        "keys": ['sousadasilva2012'],
        "note": '',
    },
    {
        "id": 'barnaba',
        "name": 'Barnaba',
        "keys": ['bottaro2019'],
        "note": '',
    },
    {
        "id": 'arnott-arna',
        "name": 'Arnott A-RNA fiber model (MDATK helix builder)',
        "keys": ['arnott1972'],
        "note": "Monomer coordinates from AmberTools' dat/leap/parm/nucgen.dat ($ARNA).",
    },
    {
        "id": 'arnott-bdna',
        "name": 'Arnott B-DNA fiber model (MDATK helix builder)',
        "keys": ['arnott1972dna'],
        "note": ("Base coordinates from AmberTools' dat/leap/parm/nucgen.dat ($ABDNA); the sugar-phosphate "
                 "backbone is the crystal-derived B-DNA unit."),
    },
    {
        "id": 'phenix',
        "name": 'Phenix',
        "keys": ['liebschner2019phenix'],
        "note": '',
    },
    {
        "id": 'phenix_rsr',
        "name": 'phenix.real_space_refine',
        "keys": ['afonine2018rsr'],
        "note": '',
    },
    {
        "id": 'coot',
        "name": 'Coot',
        "keys": ['emsley2010coot', 'casanal2020coot'],
        "note": '',
    },
    {
        "id": 'acedrg',
        "name": 'AceDRG (CCP4)',
        "keys": ['long2017acedrg', 'agirre2023ccp4'],
        "note": '',
    },
    {
        "id": 'phenix_elbow',
        "name": 'eLBOW (Phenix)',
        "keys": ['moriarty2009elbow', 'liebschner2019phenix'],
        "note": '',
    },
    {
        "id": 'ccd',
        "name": 'wwPDB Chemical Component Dictionary',
        "keys": ['westbrook2015ccd'],
        "note": '',
    },
    {
        "id": 'pubchem',
        "name": 'PubChem',
        "keys": ['kim2023pubchem'],
        "note": 'Only used when SMILES are fetched on request.',
    },
    {
        "id": 'pdb-4jrd',
        "name": 'Parallel poly(A) duplex, PDB 4JRD (MDATK parallel helices and triplexes)',
        "keys": ['safaee2013'],
        "note": 'Nucleotide conformation and helix of the parallel / Hoogsteen pairings in the structure builder.',
    },
    {
        "id": 'pdb-36ll',
        "name": 'RNA duplex with an L-uridine, PDB 36LL (MDATK RNA helices with a nucleotide of the other hand)',
        "keys": ['essex2026'],
        "note": ("The C2'-endo sugar, phosphate and backbone of its L-uridine (1.35 Å), on the builder's base: what "
                 'an RNA helix gets for a nucleotide marked (L), or (D) in an L helix.'),
    },
    {
        "id": 'bdna-crystal',
        "name": 'Crystal-derived B-DNA unit (MDATK helix builder)',
        "keys": ['berman2000pdb'],
        "note": ('The mean nucleotide of 182 Watson-Crick paired, stacked BI steps (S-type, anti) of 41 DNA-only '
                 'crystal structures at 1.6 Å or better, from the PDB: 1CW9, 1D23, 1D49, 1ENN, 1FQ2, 1IKK, 1JGR, 1L6B,'
                 ' 1NVY, 1PUY, 1S2R, 1SK5, 1ZF0, 1ZF5, 1ZF7, 2QEG, 355D, 3BSE, 3DNB, 3U2N, 423D, 431D, 463D, 476D, '
                 '4C64, 4GJU, 4KW0, 4KWX, 4MKW, 4R49, 4R4D, 5CJY, 5DNB, 6CQ3, 6JKN, 6JV5, 7JLH, 7RQT, 8F2W, 8RI3 and '
                 "8RI5 (tools/derive_bdna_unit.py, tools/bdna_unit.json), on the builder's 10-fold screw; the bases "
                 'are the Arnott ones.'),
    },
    {
        "id": 'arna-crystal',
        "name": 'Crystal-derived A-RNA unit (MDATK helix builder)',
        "keys": ['klosterman1999', 'foerster2008', 'eichert2009a', 'eichert2009b', 'kiliszek2010', 'mueller1999',
                 'kondo2015', 'mooers2016', 'gasser2020', 'mair2022', 'nievergelt2024', 'blaszczyk2024',
                 'madaoui2026'],
        "note": ('The mean nucleotide and step of 95 Watson-Crick paired, stacked steps of PDB 1QCU, 2V7R, 2VUQ, '
                 '3GVN, 3NJ6, 434D, 5AY3, 5DA6, 6XUR, 7QUA, 8PFQ, 9EN6 and 9YDI (tools/derive_arna_unit.py); the '
                 'bases are the Arnott ones.'),
    },
    {
        "id": 'rna-triplex-crystal',
        "name": 'RNA triplex crystal structures (MDATK Hoogsteen helices and triplexes)',
        "keys": ['mittonfry2010', 'brown2014', 'ruszkowska2020', 'torabi2021'],
        "note": ('The stacked U·A-U / C+·G-C triples of PDB 3P22, 4PLX, 6SVS and 7JNH '
                 '(tools/derive_hoogsteen_geometry.py).'),
    },
    {
        "id": 'namd',
        "name": 'NAMD',
        "keys": ['phillips2020namd'],
        "note": 'Runs the MDFF stages, reading the Amber topology natively.',
    },
    {
        "id": 'openmm',
        "name": 'OpenMM',
        "keys": ['eastman2024openmm'],
        "note": ('Runs the MD stages of the OpenMM step, reading the Amber topology with its AmberPrmtopFile '
                 'or building an AMOEBA system from its amoeba2018.xml.'),
    },
    {
        "id": 'amoeba_bio2018',
        "name": 'AMOEBA force field (amoebabio18: proteins, nucleic acids, ions)',
        "keys": ['zhang2018amoeba', 'shi2013amoeba'],
        "note": ('The AMOEBA system of the OpenMM step: OpenMM\'s amoeba2018.xml, converted from Tinker\'s '
                 'amoebabio18.prm, whose nucleic-acid parameters (Zhang et al.) build on the protein force field '
                 '(Shi et al.); both are the references amoeba2018.xml names.'),
    },
    {
        "id": 'amoeba_water03',
        "name": 'AMOEBA03 water',
        "keys": ['ren2003amoeba'],
        "note": 'The water of amoeba2018.xml (AMOEBA03), used by the OpenMM step\'s AMOEBA system by default.',
    },
    {
        "id": 'amoeba_water14',
        "name": 'AMOEBA14 water',
        "keys": ['laury2015amoeba'],
        "note": 'The revised AMOEBA water (Tinker\'s water14.prm), chosen in the OpenMM step\'s AMOEBA section.',
    },
    {
        "id": 'amoeba_gk',
        "name": 'AMOEBA generalized Kirkwood implicit solvent',
        "keys": ['schnieders2007gk', 'corrigan2021gk'],
        "note": ('The OpenMM step\'s AMOEBA system in implicit solvent: OpenMM\'s amoeba2018_gk.xml (generalized '
                 'Kirkwood with the cavity term and WCA dispersion), which names Corrigan et al.; the method is '
                 'Schnieders & Ponder\'s.'),
    },
    {
        "id": 'gb_hct',
        "name": 'Generalized Born, HCT (Amber igb=1)',
        "keys": ['hawkins1995hct', 'hawkins1996hct'],
        "note": 'The OpenMM step\'s implicit solvent with the HCT model.',
    },
    {
        "id": 'gb_obc',
        "name": 'Generalized Born, OBC (Amber igb=2 / 5)',
        "keys": ['onufriev2004obc'],
        "note": 'The OpenMM step\'s implicit solvent with the OBC1 or OBC2 model.',
    },
    {
        "id": 'gb_gbn',
        "name": 'Generalized Born, GBn (GB-Neck, Amber igb=7)',
        "keys": ['mongan2007gbn'],
        "note": 'The OpenMM step\'s implicit solvent with the GBn model.',
    },
    {
        "id": 'gb_gbn2',
        "name": 'Generalized Born, GBn2 (GB-Neck2, Amber igb=8)',
        "keys": ['nguyen2013gbn2', 'nguyen2015gbn2na'],
        "note": ('The OpenMM step\'s implicit solvent with the GBn2 model; its nucleotides take the nucleic-acid '
                 'parameters of Nguyen et al. 2015.'),
    },
    {
        "id": 'gb_ace',
        "name": 'ACE nonpolar surface-area term',
        "keys": ['schaefer1998ace'],
        "note": 'The surface-area term the OpenMM step adds to generalized Born with \'Nonpolar surface-area term\'.',
    },
    {
        "id": 'mdff',
        "name": 'Molecular dynamics flexible fitting (MDFF)',
        "keys": ['trabuco2008mdff'],
        "note": 'The MDFF method; MDATK writes the potential with the mdff griddx formula.',
    },
    {
        "id": 'chimerax',
        "name": 'UCSF ChimeraX',
        "keys": ['meng2023chimerax', 'pettersen2021chimerax'],
        "note": 'The two most recent of the references ChimeraX asks to be cited for (docs/credits.html).',
    },
    {
        "id": 'qscore',
        "name": 'Q-score (ChimeraX qscore command)',
        "keys": ['pintilie2020qscore'],
        "note": ('The method; computed by the QScore bundle of the ChimeraX Toolshed (ChimeraX-QScore, '
                 'T. I. Croll), which refers to this paper.'),
    },
]
