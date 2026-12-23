"""Regression cases for observations, calibration windows and failed fits."""
import json
import numpy as np
import pytest
from scipy.io import loadmat
import growthpredict as gp
from growthpredict import runners, GrowthPredictError
from growthpredict.utils import validate_window_data

Y = np.array([5, 4, 6, 9, 10, 9, 5, 3, 1, 2, 1, 3, 2], dtype=float)
BOX = dict(LB=[.01, 1, 1, 1, 1, 0, 0], UB=[3, 1, 1, 5000, 30, 0, 0])


def model(tmp_path, fitopts=None, fixed=1, fit=False, data=Y):
    np.savetxt(tmp_path/'test.txt', np.c_[np.arange(len(data)), data])
    opts = gp.options_forecast_pois().replace(cadfilename1='test', flag1=gp.LM, fixI0=fixed,
                                               numstartpoints=3, B=3)
    kw = dict(input_dir=tmp_path, output_dir=tmp_path, plot=False, verbose=False, rng=7)
    if fit:
        gp.Run_Fit_GrowthModels(1, 1, len(data), opts, fitopts, **kw)
    else:
        gp.Run_Forecasting_GrowthModels(1, 1, len(data), 2, opts, fitopts, **kw)
    return loadmat(next(tmp_path.glob("Forecast-growthModel-*.mat")), simplify_cells=True)


@pytest.mark.parametrize('fit', [True, False])
def test_unresolved_observed_fit_cannot_issue_intervals(tmp_path, fit):
    with pytest.raises(GrowthPredictError, match="ObservedFitFailed"):
        model(tmp_path, dict(optimOptions=dict(MaxFunctionEvaluations=2)), fit=fit)
    assert not list(tmp_path.glob("*.mat")) and not list(tmp_path.glob("*.csv"))
    assert not json.loads(next(tmp_path.glob("runs/*/run.json")).read_text())["complete"]
    assert loadmat(next(tmp_path.glob("runs/*/failed-observed-*.mat")))["exitflag_model1d"].item() <= 0


@pytest.mark.parametrize('fit', [True, False])
def test_first_state_freed_by_bounds(tmp_path, fit):
    a=model(tmp_path, BOX, fit=fit)
    assert not a["effectiveConditionOnFirst"] and a["nEff"] == len(Y)
    first=a["f_model1_sims"][0]
    np.testing.assert_array_equal(first,np.round(first))
    sub=tmp_path/'free'; sub.mkdir()
    b=model(sub, BOX, fixed=0, fit=fit)
    np.testing.assert_allclose(a["f_model1_sims"],b["f_model1_sims"])
    np.testing.assert_allclose(a["Phatss_model1"],b["Phatss_model1"])


@pytest.mark.parametrize("failures", [{2}, {2,3}, {2,3,4,5,6,7}])
def test_refit_retries_the_same_data_and_never_uses_a_fallback(tmp_path,monkeypatch,failures):
    real=runners.fit_model
    observed=[]
    def record(*args,**kwargs):
        observed.append(args[0].copy())
        result=real(*args,**kwargs)
        if len(observed) in failures:
            return result._replace(flagg=0)
        return result
    monkeypatch.setattr(runners,"fit_model",record)
    if 3 in failures:
        with pytest.raises(GrowthPredictError,match="BootstrapIncomplete"):
            model(tmp_path)
        assert not list(tmp_path.glob("*.mat"))
        bad=loadmat(next(tmp_path.glob("runs/*/failed-bootstrap-*.mat")),simplify_cells=True)
        assert not bad["bootAccepted"][0] and "forecast_model12" not in bad
        assert int(bad["bootAccepted"].sum()) == (2 if len(failures)==2 else 0)
    else:
        w=model(tmp_path)
        assert w["bootExitflag"][0,0]==0 and w["bootExitflag"][0,1]>0
        assert w["bootAccepted"].all() and w["forecast_model12"].shape==(len(Y)+2,60)
        assert np.all(np.isnan(w["bootExitflag"][1:,1]))
        status=np.loadtxt(next(tmp_path.glob("bootstrap-status-*.csv")),skiprows=1,delimiter=',')
        np.testing.assert_array_equal(status[3:], [3,3,1,0])
    np.testing.assert_array_equal(observed[1],observed[2])


@pytest.mark.parametrize("time", [2, 1, 4, np.nan, np.inf])
def test_reject_invalid_time_index_in_loader_and_scorer(tmp_path,time):
    v=np.c_[np.arange(12),np.ones(12)]
    v[3,0]=time
    np.savetxt(tmp_path/'bad.txt',v)
    with pytest.raises(GrowthPredictError,match='TimeGrid'):
        gp.load_timeseries('bad',tmp_path)
    with pytest.raises(GrowthPredictError,match='TimeGrid'):
        gp.computeWIS(v[:3],v,np.ones((5,10)),2)


def test_pending_leads_keep_their_dates_and_must_stay_out_of_calibration():
    data=np.c_[np.arange(11),np.r_[np.ones(8),2,np.nan,4]]
    validate_window_data(data,1,1,8,3,1,1,{})
    with pytest.raises(GrowthPredictError,match='row 10'):
        validate_window_data(data,1,3,8,3,1,1,{})
    curves=np.tile(np.r_[np.ones(8),2,3,4][:,None],(1,5))
    table,_=gp.forecastScoresByHorizon(data[:8],data,curves,curves,3)
    np.testing.assert_allclose(table[-3:,8],[0,np.nan,0])
    with pytest.raises(GrowthPredictError,match="TimeGrid"):
        gp.forecastScoresByHorizon(data[:8],np.delete(data,9,0),curves,curves,3)
    with pytest.raises(GrowthPredictError,match="TimeGrid"):
        gp.computeWIS(data[:8]+[1,0],data,curves,3)


@pytest.mark.parametrize('method',[1,3,4,5])
def test_revision_rejected_after_differencing(tmp_path,method):
    series=np.c_[np.arange(11),[10,13,18,28,40,51,56,58,59,60,55]]
    np.savetxt(tmp_path/'cumulative-probe.txt',series)
    opts=gp.options_forecast().replace(cadfilename1="cumulative-probe",method1=method,dist1=method,B=2)
    for width in [9,11]:
        with pytest.raises(GrowthPredictError,match="row 11"):
            gp.Run_Forecasting_GrowthModels(1,1,width,2,opts,input_dir=tmp_path,output_dir=tmp_path,plot=False)
    assert not (tmp_path/'runs').exists()
    data=gp.load_timeseries("cumulative-probe",tmp_path)[0]
    validate_window_data(data,1,1,11,0,0,1,{})  # signed least squares supported
