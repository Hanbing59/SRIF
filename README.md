# Square Root Information Filter

## Files and Folders
- ./book_CN: translated Chinese version of the book "Factorization Methods for Discrete Sequential Estimation"
- ./book_EN: English version of the book "Factorization Methods for Discrete Sequential Estimation"
- ./doc: documentation of the ESL
- ./esl: the Estimation Subroutine Library (ESL)
- ./test: a Visual Studio project for testing the ESL
- ./gitignore
- ./README.md: the current file
- ./SRIF.sln: the Visual Studio solution that hosts the test project of the ESL

## Estimation Subroutine Library (ESL)

This Estimation Subroutine Library (ESL) provides implementations of the
algorithms described in the book "Factorization Methods for Discrete Sequential
Estimation" (see below). Primarily UDU**T and SRIF based algorithms for solving
"Kalman Filter" type problems ... both for estimation and for smoothing.

Typical applications range from navigation (e.g. GPS), radar, computer vision,
and even advanced sprinkler controls.

Keywords: UDU, kalman filter, covariance filter, square root information
filter, SRIF, navigation, smoothing

To paint with a broad and simplistic brush, if one is memory constrained or
needs the updates one point at a time, the UDU**T formulation family of
routines is probably preferable. If one's problem is naturally constructed as a
series of batches, the SRIF formulation has some advantages (in addition,
there's a fairly obvious way of exploiting parallel processing for the SRIF
case; but it's not coded in the library per se, but one can use the routines on
multiple parts of a cluster in the obvious fashion ;>).

There's a Creative Commons license and some historical overview (from
20+ years ago) in the file brtsgn.f.


---
Keith H. Bierman   khbkhb@gmail.com
5430 Nassau Circle East
Cherry Hills Village, CO 80113

## Book: Factorization Methods for Discrete Sequential Estimation

### LaTeX Compilation

The LaTeX sources can be built with a TeX Live installation that includes `latexmk`.

- `book_EN` uses pdfLaTeX.
- `book_CN` requires XeLaTeX because it uses `ctex`; pdfLaTeX fails on the Fandol fonts.
- `doc` uses pdfLaTeX.

#### Build directories

Each project writes its output to its own build directory, which is ignored by Git:

- `book_EN/build/`
- `book_CN/build/`
- `doc/build/`

#### VS Code and LaTeX Workshop

Open the repository root `SRIF` as the VS Code workspace. The included `.vscode/settings.json` configures LaTeX Workshop to:

- write output to `<project>/build/`;
- build the active chapter subfile when it is saved;
- skip automatic build-on-save for the main files (`book_EN.tex`, `book_CN.tex`, `doc.tex`), so a full book is compiled only on demand;
- select the compiler recipe from the magic comment on line 1 of the root/chapter file;
- clean auxiliary files from the active project’s build directory while keeping all PDFs.

Magic comments:

- `book_EN/book_EN.tex` and `book_EN/Ch*.tex`: `% !LW recipe = latexmk` (pdfLaTeX)
- `book_CN/book_CN.tex` and `book_CN/Ch*.tex`: `% !LW recipe = latexmk (xelatex)` (XeLaTeX)
- `doc/doc.tex`: `% !LW recipe = latexmk` (pdfLaTeX)

Typical workflow:

- Chapter only: open the chapter file, e.g. `book_EN/Ch05.tex` or `book_CN/Ch05.tex`, then save it or run **LaTeX Workshop: Build LaTeX project**. The result is `book_EN/build/Ch05.pdf` or `book_CN/build/Ch05.pdf`.
- Full book: open `book_EN/book_EN.tex` or `book_CN/book_CN.tex`, then run **LaTeX Workshop: Build LaTeX project** (`Ctrl+Alt+B`). Saving the main file alone does not trigger an automatic build.
- Use the generic **Build LaTeX project** command rather than a fixed **Recipe: ...** entry, because the generic command respects the magic comments. If selecting a recipe manually, choose **latexmk** for `book_EN` and `doc`, and **latexmk (xelatex)** for `book_CN`.
- Standalone chapter PDFs show the chapter sections but omit the chapter heading, since `\chapter{...}` is defined in the main file.

Cleaning:

- Open the relevant root file and run **LaTeX Workshop: Clean up auxiliary files**. It removes the auxiliary files in that project’s `build/` directory and preserves the PDFs, including chapter PDFs.

#### Command line

From the repository root, build with:

- English book: run `latexmk -pdf -outdir=build book_EN.tex` in `book_EN/`
- Chinese book: run `latexmk -xelatex -outdir=build book_CN.tex` in `book_CN/`
- Documentation: run `latexmk -pdf -outdir=build doc.tex` in `doc/`