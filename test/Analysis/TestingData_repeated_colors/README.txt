Repeated illumination colors: real OiS200 recordings (single camera)
====================================================================
Ten real acquisitions of one static scene, recorded with OiS200 Beta 6.0
(V5.4.4-117-g4b54f9f), sCMOS CS2100M, advanced illumination, no stimulation.
Each folder holds only info.txt and img_00000.bin (analog input, snapshots and
integrity files were dropped). Frames are cropped to 128 x 96 (hardware ROI at
X Offset 896, Y Offset 492 of the sensor) and recorded at about 9.8 slot
frames/s, so every fixture is 1 to 5 MB.

Cycle letters: R red, A amber, G green, F fluo #1 475 nm, B blank.
Exposures (ms) are the same in every fixture: R 2, A 3, G 4, F 6, B 2.5.
Slot period = exposure + 98 ms. A blank is triggered (it counts toward
FrameRateHz) but its frame is not saved in img_00000.bin.

  fixture        cycle     what it covers
  P01_RGF        RGF       no repeat (control)
  P02_RGFF       RGFF      fluo x2, adjacent (uneven)
  P03_RGRF       RGRF      red x2, evenly spaced
  P04_RRGF       RRGF      red x2, adjacent (uneven)
  P05_RGFRGF     RGFRGF    three colors x2, even
  P06_RGRGF      RGRGF     two colors x2, uneven
  P07_RGFFB      RGFFB     fluo x2 uneven + blank (24 s, 190 frames)
  P08_RGFBRGFB   RGFBRGFB  three colors x2, even, with blanks
  P09_RAGRAG     RAGRAG    amber, three colors x2, even
  P10_RAGRB      RAGRB     red x2 uneven + amber + blank (24 s, 192 frames)

The scene is static and the colors are not distinguishable by brightness, so
these fixtures check structure (which frame goes to which file, lengths, rates,
exposures, file sizes, warnings, analysis timelines), not signal values.
Frame content is checked against the raw file itself.
