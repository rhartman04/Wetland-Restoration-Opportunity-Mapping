#AUTHOR: RIKU HARTMAN
#EMAIL: hriku04@iastate.edu
#DATE:DECEMBER 13,2026
#AUTOMATING WETLAND RESTORATION OPPORTUNITY MAPPING
#AI was used to help me come up with way to turn classification into scoring form as well as trouble shooting errors that came up during the coding proccess.



import arcpy
import arcpy.sa as sa
import os
import csv
import datetime
import time

def one_file(folder, extension):
    """Find one input of the requested type in a designated folder."""
    matches = []
    for name in os.listdir(folder):
        if name.lower().endswith(extension):
            matches.append(os.path.join(folder, name))
    if len(matches) != 1:
        raise ValueError(f"Expected one {extension} in {folder}: {matches}")
    return matches[0]

def raster_tiles(folder):
    """List actual GeoTIFF files in a dedicated input folder."""
    tiles = []
    for name in os.listdir(folder):
        if name.lower().endswith((".tif", ".tiff")):
            tiles.append(os.path.join(folder, name))
    tiles.sort()
    if not tiles:
        raise ValueError("No GeoTIFFs found in " + folder)
    return tiles

def mosaic_tiles(tiles, gdb, name, pixel_type):
    """Return a single input or mosaic tiles from one product and year."""
    if len(tiles) == 1:
        return tiles[0]
    first = arcpy.Describe(tiles[0])
    for tile in tiles:
        desc = arcpy.Describe(tile)
        if desc.spatialReference.name != first.spatialReference.name:
            raise ValueError("Raster tiles use different coordinate systems: " + tile)
        if abs(desc.meanCellWidth - first.meanCellWidth) > 0.0000001:
            raise ValueError("Raster tiles use different resolutions: " + tile)
        if desc.bandCount != 1:
            raise ValueError("Expected a single-band data raster: " + tile)
    result = arcpy.management.MosaicToNewRaster(
        tiles, gdb, name, first.spatialReference, pixel_type,
        first.meanCellWidth, 1, "FIRST")
    return result.getOutput(0)

def soil_percent(table, keys):
    """Estimate hydric percentage among rated components for each map unit.
    Require at least 80 percentage points of known Yes/No ratings.
    Unknown or incomplete ratings remain missing, not zero.
    """
    total = {}
    hydric = {}
    fields = ["mukey", "comppct_r", "hydricrating"]
    with arcpy.da.SearchCursor(table, fields) as cursor:
        for key, pct, rating in cursor:
            key = str(key)
            if key not in keys or pct is None or rating is None:
                continue
            rating = rating.strip().lower()
            if rating not in ["yes", "no"] or pct <= 0:
                continue
            total[key] = total.get(key, 0) + pct
            if rating == "yes":
                hydric[key] = hydric.get(key, 0) + pct
    result = {}
    for key in total:
        if total[key] >= 80:
            result[key] = 100.0 * hydric.get(key, 0) / total[key]
    return result

def projection_transform(source, target):
    """Choose a locally ranked geographic transformation, if needed."""
    desc = arcpy.Describe(source)
    if desc.spatialReference.name == "Unknown":
        raise ValueError("Unknown coordinate system: " + source)
    choices = arcpy.ListTransformations(desc.spatialReference, target,
                                        desc.extent)
    if choices:
        return choices[0]
    else:
        return ""

def project_features(source, output, sr):
    """Project a feature class or copy it if it already uses the target CRS."""
    if arcpy.Describe(source).spatialReference.factoryCode == sr.factoryCode:
        result = arcpy.management.CopyFeatures(source, output)
    else:
        transform = projection_transform(source, sr)
        result = arcpy.management.Project(source, output, sr, transform)
    return result.getOutput(0)

def project_raster(source, output, sr, method, cell):
    """Project a raster; use nearest for classes and bilinear for elevations."""
    source_sr = arcpy.Describe(source).spatialReference
    if source_sr.factoryCode == sr.factoryCode:
        result = arcpy.management.Resample(source, output, str(cell), method)
    else:
        transform = projection_transform(source, sr)
        result = arcpy.management.ProjectRaster(source, output, sr, method,
                                                 cell, transform)
    return result.getOutput(0)

def nearby_features(source, boundary, output, gdb, sr):
    """Select only features near the county before projection and clipping."""
    label = os.path.basename(output)
    with arcpy.EnvManager(extent=None, outputCoordinateSystem=None):
        layer = arcpy.management.MakeFeatureLayer(source, label + "_layer")
        selected = arcpy.management.SelectLayerByLocation(
            layer.getOutput(0), "INTERSECT", boundary)
        raw = arcpy.management.CopyFeatures(selected.getOutput(0),
                                            os.path.join(gdb, label + "_raw"))
        projected = project_features(raw.getOutput(0),
                                     os.path.join(gdb, label + "_prj"), sr)
        result = arcpy.analysis.Clip(projected, boundary, output)
    return result.getOutput(0)

class WetlandModel:
    """Stores one county's inputs, outputs, assumptions and analysis workflow."""

    def __init__(self, root, geoid):
        self.root = root
        self.geoid = geoid.strip()
        self.cell = 30
        self.sr = arcpy.SpatialReference(5070)
        self.weights = [35, 25, 15, 15, 10]
        self.data = os.path.join(root, "data")
        self.out = os.path.join(root, "output", self.geoid)
        self.gdb = os.path.join(self.out, "results.gdb")

    def path(self, name):
        return os.path.join(self.gdb, name)

    def run(self):
        if len(self.geoid) != 5 or not self.geoid.isdigit():
            raise ValueError("Enter a five-digit county GEOID as text.")
        if sum(self.weights) != 100:
            raise ValueError("Weights must sum to 100.")
        os.makedirs(self.out, exist_ok=True)
        if not arcpy.Exists(self.gdb):
            result = arcpy.management.CreateFileGDB(self.out, "results.gdb")
            self.gdb = result.getOutput(0)
        arcpy.env.workspace = self.gdb
        arcpy.env.scratchWorkspace = self.gdb
        arcpy.env.overwriteOutput = True

        counties = one_file(os.path.join(self.data, "county"), ".shp")
        soil_gdb = one_file(os.path.join(self.data, "soil"), ".gdb")
        wet_gdb = one_file(os.path.join(self.data, "wetlands"), ".gdb")
        land_tiles = raster_tiles(os.path.join(self.data, "landcover"))
        nlcd = mosaic_tiles(land_tiles, self.gdb, "land_mosaic", "8_BIT_UNSIGNED")
        soil = os.path.join(soil_gdb, "MUPOLYGON")
        component = os.path.join(soil_gdb, "component")

        wet_matches = []
        for folder, subfolders, names in arcpy.da.Walk(wet_gdb, datatype="FeatureClass", type="Polygon"):
            for name in names:
                candidate = os.path.join(folder, name)
                fields = [field.name.upper() for field in arcpy.ListFields(candidate)]
                if "WETLAND_TYPE" in fields and "ATTRIBUTE" in fields:
                    wet_matches.append(candidate)
        if len(wet_matches) != 1:
            raise ValueError(f"Identify the current NWI wetlands polygon layer: {wet_matches}")
        wetlands = wet_matches[0]
        for item in [counties, soil, component, nlcd, wetlands]:
            if not arcpy.Exists(item):
                raise FileNotFoundError(item)
        dem_tiles = raster_tiles(os.path.join(self.data, "dem"))
        dem_source = mosaic_tiles(dem_tiles, self.gdb, "dem_mosaic", "32_BIT_FLOAT")
        arcpy.AddMessage("Inputs identified; preparing county and terrain.")

        field = arcpy.AddFieldDelimiters(counties, "GEOID")
        sql = f"{field} = '{self.geoid}'"
        selection = arcpy.analysis.Select(counties, self.path("county_raw"), sql)
        count = arcpy.management.GetCount(selection.getOutput(0))
        if int(count.getOutput(0)) != 1:
            raise ValueError("County GEOID did not select exactly one feature.")
        county = project_features(selection.getOutput(0), self.path("county"), self.sr)
        buffer_result = arcpy.analysis.Buffer(county, self.path("buffer"), "2000 Meters")
        buffer = buffer_result.getOutput(0)

        land = project_raster(nlcd, self.path("landcover"), self.sr, "NEAREST", self.cell)
        arcpy.env.outputCoordinateSystem = self.sr
        arcpy.env.snapRaster = land
        arcpy.env.cellSize = self.cell
        arcpy.env.extent = arcpy.Describe(buffer).extent

        with arcpy.EnvManager(extent=None):
            elevation = project_raster(dem_source, self.path("dem_projected"), self.sr,
                                       "BILINEAR", self.cell)

        result = arcpy.management.Clip(elevation, "#", self.path("dem_30m"), buffer)
        dem = arcpy.Raster(result.getOutput(0))
        slope = sa.Slope(dem, "DEGREE", 1)
        slope.save(self.path("slope_degrees"))
        depression = sa.Fill(dem) - dem
        depression.save(self.path("depression_m"))
        slope_score = sa.Con(slope <= 1, 5, sa.Con(slope <= 2, 4,
                      sa.Con(slope <= 3, 3, sa.Con(slope <= 5, 1, 0))))
        depression_score = sa.Con(depression >= 0.5, 5,
                           sa.Con(depression >= 0.25, 4,
                           sa.Con(depression >= 0.1, 3,
                           sa.Con(depression > 0, 1, 0))))

        arcpy.AddMessage("Calculating hydric soil percentages.")
        soil_copy = nearby_features(soil, buffer, self.path("soil_clip"), self.gdb, self.sr)
        keys = set()
        with arcpy.da.SearchCursor(soil_copy, ["MUKEY"]) as rows:
            for row in rows:
                keys.add(str(row[0]))
        ratings = soil_percent(component, keys)
        if not ratings:
            raise ValueError("No usable hydric soil ratings for this county.")
        result = arcpy.management.AddField(soil_copy, "HYDRIC_P", "DOUBLE")
        with arcpy.da.UpdateCursor(soil_copy, ["MUKEY", "HYDRIC_P"]) as rows:
            for row in rows:
                row[1] = ratings.get(str(row[0]))
                rows.updateRow(row)

        rated = arcpy.analysis.Select(soil_copy, self.path("soil_rated"), "HYDRIC_P IS NOT NULL")
        soil_raster = arcpy.conversion.PolygonToRaster(
            rated.getOutput(0), "HYDRIC_P", self.path("hydric_percent"),
            "CELL_CENTER", cellsize=self.cell)
        hydric = arcpy.Raster(soil_raster.getOutput(0))
        soil_score = sa.Con(hydric >= 80, 5, sa.Con(hydric >= 60, 4,
                     sa.Con(hydric >= 40, 3, sa.Con(hydric >= 20, 2,
                     sa.Con(hydric > 0, 1, 0)))))

        arcpy.AddMessage("Evaluating mapped wetland proximity.")
        wet_copy = nearby_features(wetlands, buffer, self.path("wetlands_clip"), self.gdb, self.sr)
        land_raster = arcpy.Raster(land)
        zeros = sa.CreateConstantRaster(0, "INTEGER", self.cell, arcpy.env.extent)
        
        old_distance = self.path("wetland_distance_m")
        if arcpy.Exists(old_distance):
            result = arcpy.management.Delete(old_distance)
        wet_count = arcpy.management.GetCount(wet_copy)
        if int(wet_count.getOutput(0)) == 0:
            existing = zeros
            proximity_score = zeros
        else:
            oid = arcpy.Describe(wet_copy).OIDFieldName
            wet_result = arcpy.conversion.PolygonToRaster(wet_copy, oid,
                self.path("wetland_source"), "CELL_CENTER", cellsize=self.cell)
            wet_source = arcpy.Raster(wet_result.getOutput(0))
            empty = arcpy.management.GetRasterProperties(wet_source, "ALLNODATA")
            if int(empty.getOutput(0)) == 1:
                existing = zeros
                proximity_score = zeros
            else:
                existing = sa.Con(sa.IsNull(wet_source), 0, 1)
                distance = sa.DistanceAccumulation(wet_source)
                distance.save(self.path("wetland_distance_m"))
                proximity_score = sa.Con(distance <= 100, 5,
                                  sa.Con(distance <= 250, 4,
                                  sa.Con(distance <= 500, 3,
                                  sa.Con(distance <= 1000, 1, 0))))

        land_score = sa.Con(land_raster == 82, 5,
                     sa.Con(land_raster == 81, 4,
                     sa.Con(land_raster == 71, 3, 0)))

        land_score = sa.SetNull((land_raster == 0) | (land_raster == 255), land_score)

        factors = [soil_score, depression_score, slope_score, proximity_score, land_score]
        names = ["soil_score", "depression_score", "slope_score", "proximity_score", "land_score"]
        combined = factors[0] * (self.weights[0] / 5.0)
        for i in range(len(factors)):
            sa.ExtractByMask(factors[i], county).save(self.path(names[i]))
            if i > 0:
                combined = combined + factors[i] * (self.weights[i] / 5.0)

        excluded = sa.Con(existing == 1, 1, sa.Con(land_score == 0, 1, 0))
        score = sa.SetNull(excluded, combined)
        score_path = self.path("restoration_score")
        sa.ExtractByMask(score, county).save(score_path)
        classes = sa.Con(combined >= 80, 5, sa.Con(combined >= 60, 4,
                  sa.Con(combined >= 40, 3, sa.Con(combined >= 20, 2, 1))))
        final = sa.Con(excluded, 0, classes)
        class_path = self.path("restoration_classes")
        sa.ExtractByMask(final, county).save(class_path)

        arcpy.AddMessage("Writing acreage summary and candidate polygons.")
        check = arcpy.management.GetRasterProperties(class_path, "ALLNODATA")
        if int(check.getOutput(0)) == 1:
            raise ValueError("No classified cells; check input coverage and CRS.")
        result = arcpy.management.BuildRasterAttributeTable(class_path, "Overwrite")
        counts = {}
        with arcpy.da.SearchCursor(class_path, ["Value", "Count"]) as rows:
            for value, number in rows:
                counts[value] = number
        labels = ["Excluded", "Very low", "Low", "Moderate", "High", "Very high"]

        county_oid = arcpy.Describe(county).OIDFieldName
        county_grid = arcpy.conversion.PolygonToRaster(county, county_oid,
                     self.path("county_grid"), "CELL_CENTER", cellsize=self.cell)
        result = arcpy.management.BuildRasterAttributeTable(county_grid.getOutput(0), "Overwrite")
        county_cells = 0
        with arcpy.da.SearchCursor(county_grid.getOutput(0), ["Count"]) as rows:
            for row in rows:
                county_cells += row[0]
        missing = county_cells - sum(counts.values())
        if missing < 0:
            raise RuntimeError("Class grid exceeds county grid; check alignment.")
        assessed = sum(counts.get(v, 0) for v in range(1, 6))
        if assessed == 0:
            arcpy.AddWarning("No eligible assessed cells. Check data coverage and land cover codes.")
        if missing > 0:
            arcpy.AddWarning(f"Unassessed cells: {missing:,}; inspect input coverage.")
        with open(os.path.join(self.out, "acreage_summary.csv"), "w", newline="", encoding="utf-8") as file:
            writer = csv.writer(file)
            writer.writerow(["Class", "Label", "Cells", "Acres"])
            for value in range(6):
                number = counts.get(value, 0)
                writer.writerow([value, labels[value], number, round(number * self.cell**2 / 4046.8564224, 2)])
            writer.writerow(["NoData", "Unassessed", missing, round(missing * self.cell**2 / 4046.8564224, 2)])
        candidate_path = self.path("high_opportunity_polygons")
        if counts.get(4, 0) + counts.get(5, 0) > 0:
            high = sa.SetNull(arcpy.Raster(class_path) < 4, arcpy.Raster(class_path))
            high.save(self.path("high_opportunity"))
            result = arcpy.conversion.RasterToPolygon(self.path("high_opportunity"),
                     candidate_path, "NO_SIMPLIFY", "Value")
        else:
            for path in [candidate_path, self.path("high_opportunity")]:
                if arcpy.Exists(path):
                    result = arcpy.management.Delete(path)
            arcpy.AddWarning("No high or very high cells under the selected weights.")
        with open(os.path.join(self.out, "run_info.txt"), "w", encoding="utf-8") as file:
            file.write(f"Run: {datetime.datetime.now().isoformat()}\nCounty: {self.geoid}\n")
            file.write(f"Weights: {self.weights}\nCell size: {self.cell} m\n")
            for item in [counties, soil, component, wetlands] + land_tiles + dem_tiles:
                file.write(os.path.relpath(item, self.root) + "\n")
        arcpy.AddMessage("Results folder: " + self.out)
        return class_path

def main(root, geoid):
    start = time.time()
    checked_out = False
    try:
        if arcpy.CheckExtension("Spatial") != "Available":
            raise RuntimeError("Spatial Analyst extension unavailable.")
        arcpy.CheckOutExtension("Spatial")
        checked_out = True

        with arcpy.EnvManager(extent=None, mask=None, snapRaster=None,
                              cellSize=None, outputCoordinateSystem=None,
                              workspace=None, scratchWorkspace=None,
                              geographicTransformations=None):
            model = WetlandModel(root, geoid)
            result = model.run()
        elapsed = time.time() - start
        with open(os.path.join(model.out, "run_info.txt"), "a", encoding="utf-8") as file:
            file.write(f"Processing time: {elapsed:.1f} seconds\n")
        arcpy.AddMessage(f"Finished in {elapsed:.1f} seconds.")
        return result
    except Exception as error:
        arcpy.AddError(str(error))
        arcpy.AddError(arcpy.GetMessages(2))
        raise
    finally:
        if checked_out:
            arcpy.CheckInExtension("Spatial")


if __name__ == "__main__":
    root = arcpy.GetParameterAsText(0)
    geoid = arcpy.GetParameterAsText(1)
    output = main(root, geoid)
    arcpy.SetParameterAsText(2, output)
