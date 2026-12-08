import numpy as np
from scipy import ndimage as ndi

from terrain_pipeline.plateau_atlas import PlateauAtlas, ALGORITHM, edge_distance
from terrain_pipeline.plateau_b3 import prepare_b3_atlas


def test_b3_keeps_component_area_and_rolls_off_rim(tmp_path):
    labels=np.zeros((100,110),dtype=np.int32)
    labels[15:52,19:40]=1
    labels[55:88,64:98]=2
    land=np.ones_like(labels,bool)
    origin=(-44000.,-12000.)
    path=tmp_path/"b4.npz"
    np.savez(path,algorithm=ALGORITHM,world_seed=7,origin_m=origin,spacing_m=2880.,
             labels=labels,land=land,inside_m=edge_distance(labels,2880.))
    first=PlateauAtlas.load(prepare_b3_atlas(path))
    second=PlateauAtlas.load(prepare_b3_atlas(path,rim_variation=True))
    assert first.spacing_m==second.spacing_m==960.
    assert np.array_equal(first.labels,second.labels)
    assert np.array_equal(first.inside_m,second.inside_m)
    assert np.any(first.labels!=labels.repeat(3,axis=0).repeat(3,axis=1))
    for key in (1,2):
        cells=(first.labels==key)
        assert cells.sum()==9*np.count_nonzero(labels==key)
        assert ndi.label(cells)[1]==1
        band=cells & (first.inside_m<15000)
        assert np.any(second.rim_profile[band]<64) and np.any(second.rim_profile[band]>192)
    shifted=(first.origin_m[0]+16*960.,first.origin_m[1]+24*960.)
    full=second.rim_weight(7,first.origin_m,(100,110),960.)
    cut=second.rim_weight(7,shifted,(34,38),960.)
    np.testing.assert_array_equal(full[24:58,16:54],cut)

