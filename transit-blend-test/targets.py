"""The three stars, and the events chosen for them. Ephemerides are the published ones, used to place windows only.Each event is (sector, camera, CCD, cycle number)."""
TARGETS = {
    "candidate": dict(tic=224279805, ra=355.738641, dec=-40.772175, t0=1369.72398, p=22.984167, dur=5.85, depth=7247,
                      events=[(2, 2, 4, 0), (29, 2, 4, 32), (69, 2, 4, 79), (96, 2, 4, 111), (103, 4, 4, 122), (105, 2, 2, 124), (106, 2, 4, 125)]),
    "planet": dict(tic=277128619, ra=283.132542, dec=-78.434431, t0=2363.698425, p=21.4921464, dur=4.199, depth=5960,
                   events=[(12, 3, 1, -34), (27, 3, 2, -15), (39, 3, 1, 0), (67, 3, 2, 36), (94, 3, 2, 70), (100, 4, 3, 80), (103, 2, 1, 84)]),
    "blend": dict(tic=235684392, ra=288.092875, dec=77.922622, t0=2743.50843, p=21.7894491, dur=6.804, depth=12277,
                  events=[(17, 4, 2, -44), (23, 4, 4, -37), (41, 3, 2, -14), (53, 3, 3, 1), (73, 3, 4, 25), (79, 3, 3, 33), (86, 3, 3, 41)]),
}
