# umIT example dataset

`umIT_TryoutDataset.zip` holds a short widefield imaging recording of a mouse brain, to try umIT with real data. It is a reduced version of a full recording, created for tryout purposes.

## The experiment

- **Animal:** an anesthetized mouse expressing the calcium indicator GCaMP6s under the Thy1 promoter.
- **Stimulation:** the whiskers of the left whisker pad were stimulated with a mechanical stimulator from LabeoTech. The response is expected in the barrel cortex of the opposite (right) hemisphere.
- **Imaging:** intrinsic signal imaging (red and green light) and GCaMP6s fluorescence were recorded together, with a LabeoTech OiS200 imaging system.

The fluorescence follows the activity of the neurons. The red and green channels follow the changes in blood volume and oxygenation that come with it.

## Acquisition parameters

| Parameter | Value |
|---|---|
| Illumination channels | 3: red, green and fluorescence |
| Frame rate | 7.5 Hz in total, that is, 2.5 Hz per channel |
| Image size | 192 x 232 pixels (width x height) |
| Exposure time | 1 ms (red and green), 21 ms (fluorescence) |
| Recording length | 188 s, 471 frames per channel |

## Stimulation parameters

| Parameter | Value |
|---|---|
| Number of trials | 10, all of the same condition (`Whisker`) |
| Stimulation length | 1.44 s |
| Stimulation pattern | 10 bursts, 50 ms apart; each burst has 10 pulses of 2 ms, one every 10 ms |
| Time between two stimulations (onset to onset) | 16.7 to 19.2 s, varied at random |
| First stimulation | 10 s after the start of the recording |
| Trial length in umIT | about 16.7 s, including a baseline of 3.3 s before the stimulation (default settings) |

## Content

- `RawData/img_00000.bin`, ...: the raw images, with the channels interleaved.
- `RawData/ai_00000.bin`: the camera trigger and stimulation signals, sampled at 10 kHz.
- `RawData/info.txt`: the acquisition parameters.

## How to use it

1. Extract the zip file.
2. In *DataViewer*, choose **File > Import > from .bin** and select the `RawData` folder. Choose to import the events when asked.
3. Open one of the channels: `red.dat`, `green.dat` or `fluo.dat`.

**Settings for this dataset**

- **HemoCompute:** set `Illuminations` to **red** and **green** only. The default also includes yellow, which this dataset does not have, so the function would stop with an error. An imaging system must also be bound to the Save Folder.
- **HemoCorrection:** turn off `Amber` and keep `Red` and `Green`, for the same reason.
