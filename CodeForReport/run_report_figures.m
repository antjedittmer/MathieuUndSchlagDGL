% RUN_REPORT_FIGURES  Generates the figures of the internal report
% "Modal Analysis, Floquet Theory and Hill's Method for Determining
% Characteristic Exponents of Linear Time-Periodic Systems".
%
% Each figure function takes the figure number as first input; all further
% inputs are optional (see the help of each function).
clear; clc; close all;
figDirStr = 'figuresReport';

% Fig. 1: FFT amplitudes of the periodic Floquet eigenvector, Mathieu equation, w = 0.3
hFig = fig01_FFT_amplitude(1,figDirStr);
noFig = hFig(end).Number + 1;

% Fig. 2: Frequency branches after Peters, Mathieu equation, w = 0.3
hFig = fig02_frequency_peters(noFig,figDirStr);
noFig = hFig(end).Number + 1;

% Fig. 3: Harmonic participation after Peters, Mathieu equation, w = 0.3
hFig = fig03_harmonic_participation_peters(noFig,figDirStr);
noFig = hFig(end).Number + 1;

% Fig. 4: Frequency branches after Peters, rotor blade flapping, p = 1, gamma = 12
hFig = fig04_rotorblade_flapping_peters(noFig,figDirStr);
noFig = hFig(end).Number + 1;

% Fig. 5: Harmonic participation after Peters, rotor blade flapping, p = 1, gamma = 12
hFig = fig05_rotorblade_harmonic_peters(noFig,figDirStr);
noFig = hFig(end).Number + 1;

% Figs. 6-8: Damped Mathieu equation, Peters vs. classical construction (4 figures: 6, 7a, 7b, 8)
hFig = fig06_compare_char_exp_mathieu_damped(noFig,figDirStr); %#ok<NASGU>
