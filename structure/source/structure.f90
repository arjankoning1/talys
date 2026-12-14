program structure
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Create data files with nuclear structure information
!
! Author    : Arjan Koning
!
! 2025-12-10: Current revision
!-----------------------------------------------------------------------------------------------------------------------------------
!
!   |-------------------------------------------------------|
!   |                 STRUCTURE-2.2                         |
!   |                 Arjan Koning                          |
!   |                                                       |
!   | Email: A.Koning@iaea.org                              |
!   |-------------------------------------------------------|
!
! MIT License
!
! Copyright (c) 2025 Arjan Koning
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
! 
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
! 
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
!
! ************************** Create data files *************************
!
! machine       : subroutine for machine dependent statements
! abundancemaker: subroutine for isotopic abundances
! massmaker     : subroutine for nuclear masses
! levelmaker    : subroutine for discrete levels
! resonancemaker: subroutine for s-wave resonance parameters
! thermalmaker  : subroutine for experimental thermal cross sections
! gammamaker    : subroutine for GDR parameters
! densitymaker  : subroutine for level density parameters
! fissionmaker  : subroutine for fission parameters
! ompmaker      : subroutine for optical model parameters
! integralmaker : subroutine for integral effective cross sections
! npxsmaker     : subroutine for neutron and proton cross sections
!
  call machine
  call initmaker
  write( * , * ) " Creating abundancies "
  call abundancemaker
  write( * , * ) " Creating masses "
  call massmaker
  write( * , * ) " Creating levels "
  call levelmaker
  write( * , * ) " Creating resonances "
  call resonancemaker
  write( * , * ) " Creating thermal "
  call thermalmaker
  write( * , * ) " Creating gammas "
  call gammamaker
  write( * , * ) " Creating densities "
  call densitymaker
  write( * , * ) " Creating fission "
  call fissionmaker
  write( * , * ) " Creating omp "
  call ompmaker
  write( * , * ) " Creating integral "
  call integralmaker
  write( * , * ) " Creating TENDL_npxs "
  call npxsmaker
end program structure
! Copyright A.J. Koning 2025
