from matplotlib import lines
import numpy as np
import sys
import os 
import pathlib
import gmsh
import json
import copy
import sympy as sp
import math
import pathlib as Path

occ = gmsh.model.occ
mesh = gmsh.model.mesh
model = gmsh.model


class Equation:
    
    def __init__(self, json_file):
       self.jsonfile = json_file
    

    def WriteJson(self, points):

        # Read the file
        with open(self.jsonfile, "r") as f:
            data = json.load(f)
            
        # Modify the points
        data["ReservoirData"]["reservoir_points"] = points

        # Write it back
        with open(self.jsonfile, "w") as f:
            json.dump(data, f, indent=4)
    
    


class GmsH:
    
    def __init__(self, json_file):
        self.json = json_file
        self.gridSurfs = []
        self.transfin = {}
        
        
    def ReadJSON(self):
        
        """READ JSON FILE\n
        The function is responsible for reading and storing all the data relevant information from the JSON file. 
        Any missing of information that can not be handle for the Deafault section will be raised as an error.
        The ID of each element has to be unique, otherwise a ValueError will be raised.
        """
        filejson = self.json.name
        
        print(f"Reading JSON file: {filejson}")
        
        #READ JSON FILE
        file = self.json
        points = None
        with open(file, 'r') as f:
            self.file = json.load(f)
            self.name = self.file["MeshData"]["file"]
           
        fileJson = self.file
        for key, value in fileJson.items():
            if key == "ReservoirData":
                reservoir_data = value
                self.shape = reservoir_data["shape"]if "shape" in reservoir_data else None
                if self.shape is not None:
                   points = self.Geometry()
            elif key == "DefaultReservoirData":
                default_reservoir_data = value
            
            elif key == "WellboreData":
                wellbore_data = value
            elif key == "DefaultWellboreData":
                default_wellbore_data = value
            
                
        #RESERVOIR DATA
        #____________________________________________________________________
        
        self.reservoir_points = points if points else reservoir_data["reservoir_points"] if "reservoir_points" in reservoir_data else KeyError("Reservoir shape not defined in JSON")
        self.layers = (reservoir_data["layers"] if "layers" in reservoir_data else default_reservoir_data["layers"])
        self.rheight = reservoir_data["height"] / self.layers # all layers with the same height
        self.hy_div = reservoir_data["hyz_div"] if "hyz_div" in reservoir_data else default_reservoir_data["hyz_div"]
        self.hz_div = (reservoir_data["hyz_div"] + 1) if "hyz_div" in reservoir_data else (default_reservoir_data["hyz_div"] + 1)
        self.ReservoirID = {}
        self.ReservoirID["volume_reservoir"] = reservoir_data["matid"] if "matid" in reservoir_data else default_reservoir_data["matid"]        
        DaTaReservoir = reservoir_data["BCs"] if "BCs" in reservoir_data else default_reservoir_data["BCs"]
        
        
        for BCs in DaTaReservoir:
            name = BCs["name"]
            
            match name:
                case "surface_farfield":
                    self.ReservoirID["surface_farfield"] = BCs["matid"]
                    
                case "surface_cap_rock":
                    self.ReservoirID["surface_cap_rock"] = BCs["matid"]
                    
         
        #WELLBORE DATA
        #____________________________________________________________________
        self.wellboreData = []
        self.WellboreID = {}
        if "index_1" in wellbore_data:
           
            for key, wells in wellbore_data.items():
                for value in wells:
                    # geometry values 
                    # -------------------------------
                    radius = value["radius"] if "radius" in value else KeyError("Radius not found")
                    wlength = value["length"] if "length" in value else KeyError("Length not found")
                    coords = value["coords"] if "coords" in value else KeyError("Coords not found")
                    exc = value["eccentricity"] if "eccentricity" in value else 0.0
                    if isinstance(exc, (list, tuple)):  # [x, y, z] form: only the vertical (z) offset is used
                        exc = float(exc[2])
                    rotation = value["rotation"] if "rotation" in value else KeyError("Rotation not found")
                    layer = value["layer"] if "layer" in value else KeyError("Layer not found")
                    
                    # meshing values
                    # -------------------------------
                    d_div = value["mesh"]["d_div"] if "d_div" in value["mesh"] else default_wellbore_data["mesh"]["d_div"]
                    d_prog = value["mesh"]["d_prog"] if "d_prog" in value["mesh"] else default_wellbore_data["mesh"]["d_prog"]
                    bump = value["mesh"]["w_bump"] if "w_bump" in value["mesh"] else default_wellbore_data["mesh"]["w_bump"]
                    w_div = value["mesh"]["w_div"] if "w_div" in value["mesh"] else default_wellbore_data["mesh"]["w_div"] if "default_wellbore_data" in locals() else round(wlength/3,0)
                    self.wellboreData.append((radius, wlength, coords, exc, rotation, layer,d_div, d_prog, bump, w_div))
                    
                    try: 
                        self.WellboreID.setdefault(key, {
                        "curve_wellbore": value["matid"],
                        "surface_wellbore_cylinder": value["matidSurf"] ,
                        "surface_wellbore_toe": value["matidToeSurf"],
                        "surface_wellbore_heel": value["matidHeelSurf"],
                        "box": value["matidBox"]               
                                               }) 
                    
                    except:
                        raise KeyError(f"matid, matidSurf, matidToeSurf, matidHeelSurf or matidBox not found in wellbore data for {key}")
                               
                    DaTaWellbore = value["BCs"] if "BCs" in value and len(value["BCs"]) == 2 else KeyError("BCs not found or incomplete in wellbore data")
                    
                    for i, IDs in enumerate(DaTaWellbore):
                        name = IDs["name"]
                        id = key
                        
                        match name:
                            case "point_heel":
                                self.WellboreID[id]["point_heel"] = IDs["matid"]
                                
                            case "point_toe":
                                self.WellboreID[id]["point_toe"] = IDs["matid"]
        
        # FOR SINGLE WELLBORE DATA without index_1, index_2, etc.
        #______________________________________________________________________________                                               
        else:
            radius = wellbore_data["radius"]
            wlength = wellbore_data["length"]
            coords = wellbore_data["eccentricity"]
            exc = 0.0
            rotation = wellbore_data["rotation"] if "rotation" in wellbore_data else 0
            layer = wellbore_data["layer"] if "layer" in wellbore_data else [1]
            d_div = wellbore_data["d_div"] if "d_div" in wellbore_data else 5
            d_prog = 1
            bump = 1
            w_div = 1
            self.wellboreData.append((radius, wlength, coords, exc, rotation, layer,d_div, d_prog, bump, w_div))


        # ID VERIFICATION           
        #______________________________________________________________________________
        for i, lids in enumerate(self.WellboreID.values()):
            
            for nids in list(self.WellboreID.values())[i+1:]:
                
                if any(value in nids.values() for value in lids.values()):
                    raise ValueError(f"Duplicate IDs found in wellbore data: index_{i+1} and index_{i+2}\n"
                                     f"WellBore IDs are duplicated or not identified")
            
        
                        
    
    def CreateReservoir(self):
        
        """CREATE RESERVOIR MESH\n
        This function do not actually creates the reservoir mesh but the boundaries of the reservoir mesh
        based on the points defined by the shape. 
        This boundaries will be completed by the boundaries of the wellbore grids that is defined in the 
        function WellboreGrid(), where the surfaces are then created.
        The prescrited shapes are rectangle, ellipse and capsule_shape. Also dealing with shape defined 
        by points."""
        
        print("Creating reservoir bottom surface...")
        
        
        # TOLERANCE SETTINGS FOR THE MESH
        #______________________________________________________________________
        gmsh.initialize()
        gmsh.option.setNumber("Geometry.MatchMeshTolerance", 1e-10)
        gmsh.option.setNumber("Geometry.Tolerance", 1e-10)
        gmsh.option.setNumber("Mesh.ToleranceReferenceElement", 1e-10)
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.option.setNumber("Geometry.SnapPoints", 0) # snap point on (1) or off (0)
        
        sides = len(self.reservoir_points)
        lines = []
        
        # RECTANGLE 
        if self.shape is not None:    
            if self.shape["type"] == "rectangle":
                for i, (x, y) in enumerate(self.reservoir_points):
                    occ.addPoint(x, y, 0, tag = i+1)
                occ.synchronize()
                
                for i in range(sides):
                    lines.append(occ.addLine(i+1, (i+1) % sides + 1))
                occ.synchronize()
            
            #ELLIPSE BY POINTS    
            elif self.shape["type"] == "ellipse_pts":
                for i, (x, y) in enumerate(self.reservoir_points):
                    occ.addPoint(x, y, 0, tag = i+1)
                occ.synchronize()

                for i in range(sides):  
                    # doing it by the points list to ensure the correct order
                    lines.append(occ.addLine(i+1, (i+1) % sides + 1))
                occ.synchronize()
            
            # ELLIPSE
            elif self.shape["type"] == "ellipse":
                x = self.reservoir_points[0][0]
                y = self.reservoir_points[0][1]
                z = 0.
                lines.append(occ.addEllipse(x, y, z, self.shape["length"]/2, self.shape["width"]/2))
                occ.synchronize()
                num_div = int(self.shape["length"]/10)
                
                for l in lines:
                    mesh.setTransfiniteCurve(l, num_div +1)
                occ.synchronize()
            
            # CAPSULE SHAPE
            elif self.shape["type"] == "capsule_shape":
                for i, (x, y) in enumerate(self.reservoir_points):
                    occ.addPoint(x, y, 0, tag = i+1)
                occ.synchronize()
                
                for i in range(sides):
                    p1 = i + 1
                    p2 = (i + 1) % sides + 1
                    x1, y1 = gmsh.model.getValue(0, p1, [])[:2]
                    x2, y2 = gmsh.model.getValue(0, p2, [])[:2]
                    
                    if x1 == x2:
                        pc = occ.addPoint(x1, (y1 + y2) / 2, 0)
                        lines.append(occ.addCircleArc(p2, pc, p1))
                        occ.synchronize()
                        occ.remove([(0, pc)])
                        occ.synchronize()
                        
                    else:
                        lines.append(occ.addLine(p1, p2))
                        occ.synchronize()
        
        # SHAPE BY POINTS       
        else:
            for i, (x, y) in enumerate(self.reservoir_points):
                occ.addPoint(x, y, 0, tag=i + 1)
            occ.synchronize()
            lines = []
            sides = len(self.reservoir_points)
            
            for i in range(sides-1):
                start = i + 1
                end = (i + 1) % sides + 1
                lines.append(occ.addLine(start, end))
                occ.synchronize()

        b_lines = []
        self.farfield = []

        b_lines.extend(lines)
        loop = occ.addCurveLoop(lines, 1)
        occ.synchronize()
        
        self.caprock = []
        self.reservoirBase =[loop]
        
        return
     



    def WellboreGrid(self):
        
        """WELLBORE GRID\n
        The function cretes the wellbore grid contours and the surfaces of the wellbore grid and reservoir already
        connected. 
        It created, from the wellbore dimentions, the surfaces of boxes that will recive it, use the boundaries 
        of this surfaces to create the surface of the reservoir using the lines of wellbore grid surfaces, what 
        garantees the connectivity between the surfaces."""
        
        print("Creating wellbore grid bottom surface(s)...")
        
        self.grid_base = []
        for i, (radius, wlength, coords, exc, rotation, layer,d_div, d_prog, bump, w_div) in enumerate(self.wellboreData):
            
            self.well_layers = layer
            influence = 1.2
            L = influence * wlength/2
    
            width = self.rheight/2

            if radius > width:
                raise ValueError("Wellbore radius exceeds reservoir height")
            
            #COORDINATES OF THE WELLBORE GRID 
            #______________________________
            x = int(coords[0])
            y = int(coords[1])
            z = 0.0

            # WELLBORE GRID BOTTOM SURFACE CONSTRUCTION
            p1 = occ.addPoint(x - L, y - width, z)
            p2 = occ.addPoint(x + L, y - width, z)
            p3 = occ.addPoint(x + L, y + width, z)
            p4 = occ.addPoint(x - L, y + width, z)

            l1 = occ.addLine(p1, p2)
            l2 = occ.addLine(p2, p3)
            l3 = occ.addLine(p4, p3)
            l4 = occ.addLine(p1, p4)
            occ.synchronize()
            
            lines = [l1, l2, l3, l4]
            loop = occ.addCurveLoop(lines, i+2)
            grid = occ.addPlaneSurface([loop], i+2)
            self.grid_base.append(grid)
            self.caprock.append(grid) if grid not in self.caprock else None
            occ.synchronize()
           
            self.transfin.clear()
            x_lines, y_lines,z_lines = self.Orintation(grid)
            self.transfin[grid] = (x_lines, y_lines, z_lines)
            
            if rotation != 0:
                angle = np.radians(rotation)
                all_grid_entities = (
                    [(0, p) for p in [p1, p2, p3, p4]] +
                    [(1, l) for l in [l1, l2, l3, l4]] +
                    [(2, grid)]
                )
                occ.rotate(all_grid_entities, x, y, z, 0, 0, 1, angle)
                occ.synchronize()
                
            self.reservoirBase.extend([loop])
            
            for surf, (x_lines, y_lines, z_lines) in self.transfin.items():
                self.mesh_lines(surf, x_lines, y_lines, z_lines, w_div, bump) 
                
            self.transfin.clear()  
   
        surf = occ.addPlaneSurface([self.reservoirBase[tag] for tag in range(len(self.reservoirBase))])
        occ.synchronize()
        self.caprock.append(surf) if surf not in self.caprock else None
        
        # for tag in self.caprock:   
        #     print(tag)
                
    
    
    def RemoveBox(self, layer):
        
        """REMOVE BOX\n
        This sunfciton is responsable for removing the volume of the wellbore grid according to the 
        layer of the wellbore. 
        The layers of the wellbore defined in the JSON file are used to identify the volume of the 
        wellbore grid to be removed. 
        At the end, the function returns the points, lines and surfaces of the grid to be used for 
        buinding the connectivity between the wellbore and the reservoir mesh."""
        
        gridpts = []
        gridlines = []
        gridsurfs = []
        
        volumes = occ.getEntities(3)
        for i, (dimv, v) in enumerate(volumes):
            vol = layer
            if dimv == 3 and v == vol:
                sup = model.getBoundary([(dimv, v)], oriented=False)
                for dims, s in sup:
                    lin = model.getBoundary([(dims, s)], oriented=False)
                    for diml, l in lin:
                        if l not in gridlines:
                            gridlines.append(l)
                        else:
                            continue
                        pt = model.getBoundary([(diml, l)], oriented=False)
                        for dimp, p in pt:
                            if p not in gridpts:
                                gridpts.append(p)
                            else:
                                continue
                    gridsurfs.append(s)
                occ.remove([(dimv, v)])    
                occ.synchronize()         
            

        return gridpts, gridlines, gridsurfs
    
    
    
    def mesh_lines(self, surf, x_lines, y_lines, z_lines, w_div, bump):
    
        for line in x_lines:
            gmsh.model.mesh.setTransfiniteCurve(line, w_div +1, "Bump", bump)
            # print(f"X_lines: {line}")
        for line in y_lines:
            gmsh.model.mesh.setTransfiniteCurve(line, self.hy_div +1)
            # print(f"Y_lines: {line}")
        for line in z_lines:
            gmsh.model.mesh.setTransfiniteCurve(line, self.hz_div)
            # print(f"Z_lines: {line}")

        gmsh.model.mesh.setTransfiniteSurface(surf)
        gmsh.model.mesh.setRecombine(2, surf) 
        occ.synchronize()
        
        # self.generate(vizualization = True)
    
    
    
    def Orintation(self, surf):
        x_lines = []
        y_lines = []
        z_lines = []
        
        for dim, line in gmsh.model.getBoundary([(2, surf)], oriented=True):

            if dim != 1:
                continue

            pts = gmsh.model.getBoundary([(1, line)], oriented=True)
            p1, p2 = pts[0][1], pts[1][1]

            x1, y1, z1 = gmsh.model.getValue(0, p1, [])
            x2, y2, z2 = gmsh.model.getValue(0, p2, [])

            dx = abs(x2 - x1)
            dy = abs(y2 - y1)
            dz = abs(z2 - z1)

            if dx > dy and dx > dz:
                x_lines.append(line)
                # gmsh.model.mesh.setTransfiniteCurve(line, w_div +1, "Bump", bump)

            elif dy > dx and dy > dz:
                y_lines.append(line)
                # gmsh.model.mesh.setTransfiniteCurve(line, self.hy_div +1)
            
            else:
                z_lines.append(line)
                # gmsh.model.mesh.setTransfiniteCurve(line, self.hz_div)
        
        return x_lines, y_lines, z_lines
        
        
    
    
    def cut_mesh(self):
        
        tool = [(2,s) for s in self.grid_base]
        objcts = [(2,1)]
        
        out = occ.cut(objcts, tool, removeObject=True, removeTool=False)
        occ.synchronize()
        
        for dim, tag in out[0]:
            if dim == 2:
                self.reseroirSurface = tag
                break
        return 
    
    
    def ExtrudeSurfaces(self): 
        
        """EXTRUDE SURFACES\n
        The function is responsable for extruding both the reservoir and the wellbore grid surfaces by layer.
        For each layer, the bottom surfaces are extruded with the size of the total height of the reservoir divided
        by the number of layers. 
        After each extrusion, the top surfaces generated are store and used as the bottom of the next extrusion.
        At the and of the process, the volumes of the reservoir and the wellbore grid arecreated."""

        print("Extruding bottom surfaces...")
        
        entities = (
            [(2, self.caprock[-1])]
            + [(2, s) for s in self.grid_base]
        )

        resvol = occ.extrude(
            entities,
            0, 0, self.rheight,
            numElements=[self.hz_div - 1],
            recombine=True
        )
        occ.synchronize()
        
        if self.layers == 0:
            for i, (dim, tag) in enumerate(resvol):
                if dim == 3:
                    self.caprock.append(resvol[i-1][1]) if resvol[i-1][1] not in self.caprock else None
        
        base_surfs_r = []
        base_surfs_g = []
        
        for i, (dim, tag) in enumerate(resvol):
            if dim == 3 and i <= 2:
                base_surfs_r.append(resvol[i-1][1])
            
            if dim == 3 and i > 2:
                base_surfs_g.append(resvol[i-1][1])
            
            else:
                continue
        
        volume = occ.getEntities(3) 
        surfs_ = model.getBoundary([(3, volume[0][1])], oriented=False)
        surfacenum = len(self.reservoir_points) if len(self.reservoir_points) <=4 else len(self.reservoir_points) - 1 
        
        for n in range(surfacenum):
            self.farfield.extend([surfs_[n+1][1]])
            pass
                
        volperlayer = (len(self.wellboreData) + 1) 
        
        for j in range(self.layers - 1):
            base_surfs_r, base_surfs_g =self.layersSurf(base_surfs_r, base_surfs_g)
            volume = occ.getEntities(3)
            occ.synchronize()
            
            for v, (dim, tag) in enumerate(volume[-volperlayer: ]):
    
                if dim == 3:
                    surfs_ = model.getBoundary([(dim, tag)], oriented=False)
                    
                    if v  == 0:
                        for n in range(surfacenum):
                            self.farfield.extend([surfs_[n+1][1]])
                            pass
                           
        if self.layers > 0:
            self.caprock.extend(base_surfs_r) if base_surfs_r not in self.caprock else None
            self.caprock.extend(base_surfs_g) if base_surfs_g not in self.caprock else None
        
        occ.synchronize()
        return


    def layersSurf(self,surface_res, surface_gri):

        res = []
        grid = []
 
        entities = ([(2, int(surface_res[0]))]+ [(2, s) for s in surface_gri])

        for e in entities:
            pass

        out = occ.extrude(
            entities,
            0, 0, self.rheight,
            numElements=[self.hz_div - 1],
            recombine=True
            )
    
        for s, (dim, tag) in enumerate(out):
            if dim == 3 and s < 2:
                res.append(out[s-1][1])
            
            if dim == 3 and s >= 2:
                grid.append(out[s-1][1])
            
            else:
                continue
                
        return res, grid
            
    
    def InsertWellbore(self):
        
        """INSERT WELLBORE\n
        The functions is responsable for inserting the wellbore into the reservoir mesh. 
        This is made by:
        1. Identifying the wellbore grid according to the layer given by the JSON file;
        2. Removing the volume of the wellbore grid and constructing the wellbore geometry on it;
        3. Creating the volume that connect the wellbore to the reservoir mesh, ensuring the 
           connectivity between the wellbore and the outer reservoir mesh;
        4. Call the function to create the physical groups;"""
        
        print("Inserting wellbores...")
        
        
        n_wells = len(self.wellboreData)
        
        for i, (radius, wlength, coords, exc, rotation, layer,d_div, d_prog, bump, w_div) in enumerate(self.wellboreData):
            well = i+1
            gridVol = []
            for lay in layer:
                
                volnum = (lay - 1 )*(n_wells + 1) + well + 1 # volume number to insert the wellbore, considering the layers and the number of wellbores

                gridpts, gridlines, gridsurfs = self.RemoveBox(volnum)
                n_div = int(wlength //self.rheight)
                
                floor = self.rheight * (lay - 1) 
                place = self.rheight -radius - 1e-6
                coordz = self.rheight/2 + exc
                
                x = coords[0]
                y = coords[1]
                z = floor + coordz
                
                xc = copy.deepcopy(x)
                yc = copy.deepcopy(y)
                zc = copy.deepcopy(z)
                
                x = x - wlength/2 
                                   
                s = np.sin(np.pi/4)
                r = radius * s

                
                # ADJUST THE Z COORDINATE WITH THE BOX BOUNDARIES  
                if coordz > place:
                    z = floor + place
                if coordz < - place: 
                    z = floor + radius
                

                # CENTRAL POINT OF THE WELLBORE
                p0 = occ.addPoint(x, y, z)

                # HEEL POINTS OF THE WELLBORE
                p1 = occ.addPoint(x , y - r, z + r)
                p2 = occ.addPoint(x, y + r, z + r)
                p3 = occ.addPoint(x, y + r, z- r)
                p4 = occ.addPoint(x, y - r, z - r)
                well_points_front = [p1, p2, p3, p4]
                
                # HEEL CURVES OF THE WELLBORE
                c2 = occ.addCircleArc(p2, p0, p3)
                c1 = occ.addCircleArc(p1, p0, p2)
                c3 = occ.addCircleArc(p3, p0, p4)
                c4 = occ.addCircleArc(p4, p0, p1)
                cc1 = occ.addCurveLoop([c1, c2, c3, c4])
                surface_wellbore_heel = occ.addSurfaceFilling(cc1)
                occ.synchronize()
                
                
                well_curves_front = [c1, c2, c3, c4]
                well_points_front = [p1, p2, p3, p4, p0]    
                occ.synchronize() 

                out = occ.extrude([(0, p) for p in well_points_front], wlength, 0, 0)  
                occ.synchronize()
                
                occ.remove([(out[-1])])
                occ.synchronize()            
                
                
                well_x_lines = [tag for dim, tag in out[:-1] if dim == 1]
                well_points_back = [tag for dim, tag in out if dim == 0]

                p0x = well_points_back[-1]
                occ.synchronize()
                
                # TOE CURVES OF THE WELLBORE
                c5 = occ.addCircleArc(well_points_back[0], p0x, well_points_back[1])
                c6 = occ.addCircleArc(well_points_back[1], p0x, well_points_back[2])
                c7 = occ.addCircleArc(well_points_back[2], p0x, well_points_back[3])
                c8 = occ.addCircleArc(well_points_back[3], p0x, well_points_back[0])
                cc2 = occ.addCurveLoop([c5, c6, c7, c8])
                surface_wellbore_toe = occ.addSurfaceFilling(cc2)
                occ.synchronize()

                well_curves_back =[c5, c6, c7, c8 ] 
                
                lp1 = [well_curves_front[0], well_x_lines[1], well_curves_back[0], well_x_lines[0]]
                lp2 = [well_curves_front[1], well_x_lines[2], well_curves_back[1], well_x_lines[1]]
                lp3 = [well_curves_front[2], well_x_lines[2], well_curves_back[2], well_x_lines[3]]
                lp4 = [well_curves_front[3], well_x_lines[3], well_curves_back[3], well_x_lines[0]]
                
                llp = [lp1, lp2, lp3, lp4]
                well_round_surf = []
                
                
                for lp in llp:
                    l = occ.addCurveLoop(lp)
                    surf = occ.addSurfaceFilling(l)
                    occ.synchronize()
                    well_round_surf.extend([surf])
                
                # print(f"Well round surfaces: {well_round_surf}")
                self.transfin.clear()
                
                for surf in well_round_surf:
                    x_lines, y_lines, z_lines =self.Orintation(surf)
                    self.transfin[surf] = (x_lines, y_lines, z_lines)
                    
                self.transfin[surface_wellbore_heel] = self.Orintation(surface_wellbore_heel)
                self.transfin[surface_wellbore_toe] = self.Orintation(surface_wellbore_toe)
                
                
                # ROTATION OF THE WELLBORE ENTITIES AROUND THE CENTRAL POINT OF THE WELLBORE                
                #__________________________________________________________________________
                if rotation != 0:
                    angle = np.radians(rotation)

                    # REUNITE ALL THE ENTITIES OF THE WELLBORE TO ROTATE THEM AROUND THE CENTRAL POINT
                    all_well_points = well_points_front + well_points_back 
                    all_well_curves = well_curves_front + well_curves_back + well_x_lines

                    well_entities = (
                        [(0, p) for p in all_well_points] +
                        [(1, c) for c in all_well_curves] +
                        [(2, s) for s in well_round_surf + [surface_wellbore_toe, surface_wellbore_heel]]
                    )
                    occ.rotate(well_entities, xc, yc, zc, 0, 0, 1, angle)
                    occ.synchronize()
                #___________________________________________________________________
                
                for surf, (x_lines, y_lines, z_lines) in self.transfin.items():
                    self.mesh_lines(surf, x_lines, y_lines, z_lines, w_div, bump)
                
                self.transfin.clear()
                surface_wellbbore_tamp =[surface_wellbore_heel, surface_wellbore_toe]
                
                lc_heel0 = occ.addLine(gridpts[0], well_points_front[3])
                lc_heel1 = occ.addLine(gridpts[3], well_points_front[2]) 
                lc_heel2 = occ.addLine(gridpts[7], well_points_front[1])
                lc_heel3 = occ.addLine(gridpts[4], well_points_front[0])
                occ.synchronize()
                
                lc_toe0 = occ.addLine(gridpts[1], well_points_back[3])
                lc_toe1 = occ.addLine(gridpts[2], well_points_back[2]) 
                lc_toe2 = occ.addLine(gridpts[5], well_points_back[0])
                lc_toe3 = occ.addLine(gridpts[6], well_points_back[1])
                occ.synchronize()
                
                lines_to_ccn = [lc_heel0, lc_heel1, lc_heel2, lc_heel3, lc_toe0, lc_toe1, lc_toe2, lc_toe3]

                for l in lines_to_ccn:
                    mesh.setTransfiniteCurve(l, d_div, "Progression", d_prog)
                    occ.synchronize()
                
                # BACK SURFACES
                llp_b0 = [gridlines[1], lines_to_ccn[5], -well_curves_back[2], -lines_to_ccn[4]]
                llp_b1 = [gridlines[7], lines_to_ccn[7], well_curves_back[1], lines_to_ccn[5]]
                llp_b2 = [-gridlines[8], lines_to_ccn[6], well_curves_back[0], -lines_to_ccn[7]]
                llp_b3 = [-gridlines[5], lines_to_ccn[4], well_curves_back[3], -lines_to_ccn[6]]
                
                # FRONT SURFACES
                llp_f1 = [-gridlines[3], lines_to_ccn[0], -well_curves_front[2], -lines_to_ccn[1]]
                llp_f2 = [gridlines[4], lines_to_ccn[3], -well_curves_front[3], -lines_to_ccn[0]]
                llp_f3 = [gridlines[11], lines_to_ccn[2], -well_curves_front[0], -lines_to_ccn[3]]
                llp_f4 = [-gridlines[9], lines_to_ccn[1], -well_curves_front[1], -lines_to_ccn[2]]
                
                # SIDE SURFACES
                llp_s1 = [-gridlines[10], lines_to_ccn[2], well_x_lines[1], lines_to_ccn[7]]
                llp_s2 = [-gridlines[2], -lines_to_ccn[5], well_x_lines[2], lines_to_ccn[1]]
                llp_s3 = [gridlines[6], lines_to_ccn[6], -well_x_lines[0], -lines_to_ccn[3]]
                llp_b4 = [-gridlines[0], lines_to_ccn[0], well_x_lines[3], -lines_to_ccn[4]]
                occ.synchronize()

                llp_f = [llp_b0, llp_b1, llp_b2, llp_b3, llp_f1, llp_f2, llp_f3, llp_f4, llp_s1, llp_s2, llp_s3, llp_b4]
                
                surf_connect_front = []
                surf_connect_back = []
                surf_connect_sides = []
                
                # CREATE SURFACES CONNECTING THE WELLBORE TO THE RESERVOIR
                for k, lp in enumerate(llp_f):
                    l = occ.addCurveLoop(lp)
                    surf = occ.addSurfaceFilling(l)
                    occ.synchronize()
                    
                    mesh.setTransfiniteSurface(surf)
                    mesh.setRecombine(2, surf)
                    occ.synchronize()
                    
                    if k < 4:
                        surf_connect_back.append(surf)
                        
                    elif 4 <= k < 8:
                        surf_connect_front.append(surf)
                        
                    else:
                        surf_connect_sides.append(surf)
  
                self.transfin.clear()
                
                for s in gridsurfs:
                    self.transfin[s] = self.Orintation(s)
                    
                for surf, (x_lines, y_lines, z_lines) in self.transfin.items():
                    self.mesh_lines(surf, x_lines, y_lines, z_lines, w_div  , bump)
                self.transfin.clear()
                occ.synchronize()
                
                sides_vol = [
                    [well_round_surf[0], surf_connect_back[2], surf_connect_front[2], surf_connect_sides[0], surf_connect_sides[2], gridsurfs[5]],
                    [well_round_surf[1], surf_connect_back[1], surf_connect_front[3], surf_connect_sides[1], surf_connect_sides[0], gridsurfs[3]],
                    [well_round_surf[2], surf_connect_back[0], surf_connect_front[0], surf_connect_sides[1], surf_connect_sides[3], gridsurfs[0]],
                    [well_round_surf[3], surf_connect_back[3], surf_connect_front[1], surf_connect_sides[2], surf_connect_sides[3], gridsurfs[1]],
                    [surf_connect_back[3], surf_connect_back[2], surf_connect_back[1], surf_connect_back[0], gridsurfs[2], surface_wellbbore_tamp[1]],
                    [surf_connect_front[3], surf_connect_front[2], surf_connect_front[1], surf_connect_front[0], gridsurfs[4], surface_wellbbore_tamp[0]]
                ]

                lvl = []
                
                for lis in sides_vol:
                    lvl.extend([lis])

                occ.synchronize()
                
                for m, vol in enumerate(lvl):
                    n1 = occ.getEntities(2)
                    vl = occ.addSurfaceLoop(vol)
                    v =occ.addVolume([vl])
                    occ.synchronize()
                    
                    n2 = occ.getEntities(2)

                    if len(n2) - len(n1) > 0:
                        for n in n2:
                            if n not in n1:
                                print(f"The new surface created is {n}")
                                n3 = n[1]
                    try:
                        x_lines, y_lines, z_lines = self.Orintation(n3)
                        self.mesh_lines(n3, x_lines, y_lines, z_lines, w_div, bump)
                        occ.synchronize()
                        
                        new_loop_surf = list({tag for _, tag in model.getBoundary([(3, v)], oriented=False)})
                       
                        for old in vol:
                            if old not in new_loop_surf:
                                print(f"The rejected surface in volume {m} is {old}")
                                occ.synchronize()
                        
                    except:
                        pass
                    
                    occ.synchronize()              
                    mesh.setTransfiniteVolume(v)
                    mesh.setRecombine(3, v)
                    gridVol.append(v)
                    
                occ.synchronize()
                
                # print(f"The round of the wellbore is {well_round_surf}")
                self.SetPhysicalGroups(well_round_surf, surface_wellbore_toe, surface_wellbore_heel, well_x_lines, well_curves_front, well_curves_back, gridVol, i)

        self.SetPhysicalGroups()
        return 0
    
    
    
    
    def SetPhysicalGroups(self, well_round_surf = None, surface_wellbore_toe = None, surface_wellbore_heel = None, well_x_lines = None, well_curves_front = None, well_curves_back = None, gridVol = None, i = None):
        
        """PHYSICAL GROUPS\n
        The function is reponsable for creating the physical groups of the wellbore and reservoir usded in the 
        simulation. 
        The physical groups are created using the IDs defined in the JSON file.
        1. well_round_surf = surfaces of the wellbore
        2. surface_wellbore_toe = surface of the toe of the well
        3. surface_wellbore_heel = surface of the heel of the well
        4. well_x_lines = lines of the wellbore
        5. well_curves_front = curves of the front of the wellbore
        6. well_curves_back = curves of the back of the wellbore
        7. gridVol = volume of the wellbore
        8. i = index of the wellbore in the list of wellbores"""
        
        print("Creating physical groups...")
    
        volume = model.getEntities(3)
        volume_reservoir = []
        
        for dim, tag in volume:
            if dim == 3:
                volume_reservoir.append(tag)
    
        if well_round_surf:

            pts = [tag for dim, tag in model.getBoundary([(1,well_x_lines[0])], oriented=False)]
            occ.synchronize()
            point_toe, point_heel = pts[0], pts[1]
            n:int = i + 1 # wellbore number 
            
            model.addPhysicalGroup(0, [point_toe], name=f"point_toe_{n}", tag = self.WellboreID[f"index_{n}"]["point_toe"])
            model.addPhysicalGroup(0, [point_heel], name=f"point_heel_{n}", tag = self.WellboreID[f"index_{n}"]["point_heel"])
            occ.synchronize()
           
            model.addPhysicalGroup(1, [well_x_lines[0]], name=f"curve_wellbore_{n}", tag = self.WellboreID[f"index_{n}"]["curve_wellbore"])
            model.addPhysicalGroup(1, well_curves_front, name=f"curve_toe_{n}", tag = self.WellboreID[f"index_{n}"]["point_toe"])
            model.addPhysicalGroup(1, well_curves_back, name=f"curve_heel_{n}", tag = self.WellboreID[f"index_{n}"]["point_heel"])
            occ.synchronize()
           
            
            model.addPhysicalGroup(2, well_round_surf, name=f"surface_wellbore_cylinder_{n}", tag = self.WellboreID[f"index_{n}"]["surface_wellbore_cylinder"])
            model.addPhysicalGroup(2, [surface_wellbore_toe], name=f"surface_wellbore_toe_{n}", tag = self.WellboreID[f"index_{n}"]["surface_wellbore_toe"])
            model.addPhysicalGroup(2, [surface_wellbore_heel], name=f"surface_wellbore_heel_{n}", tag = self.WellboreID[f"index_{n}"]["surface_wellbore_heel"])
            # print(f"box tag = {type(self.WellboreID[f'index_{n}']['box'])}")
            # Do NOT create a "box_{n}" physical group: these volumes are already in "volume_reservoir",
            # and NeoPZ's TPZGmshReader creates one element per group membership, so a second group
            # duplicates every box element and BuildConnectivity fails (TPZGeoEl::WhichSide DebugStop).
            # model.addPhysicalGroup(3, gridVol, name=f"box_{n}", tag = self.WellboreID[f"index_{n}"]["box"])
            occ.synchronize()
            return
           
        model.addPhysicalGroup(2, self.farfield, name=f"surface_farfield", tag = self.ReservoirID["surface_farfield"])
        # print(f"Farfield = {self.farfield}")
        model.addPhysicalGroup(2, self.caprock, name=f"surface_cap_rock", tag = self.ReservoirID["surface_cap_rock"])
        model.addPhysicalGroup(3, volume_reservoir, name=f"volume_reservoir", tag = self.ReservoirID["volume_reservoir"]) 
        occ.synchronize()
        return
    
    
    def SavePNG(self, folder, name, num:int = 3):
        """
        SAVE PNG\n
        This function is responsable for saving the gmsh visualization into a png image.
        1. Folder is the path of the folder to save the image.
        2. Name is the name of the image.
        4. Num is the number of images to be generated and also the idenx of the name 
            'name_num.png".
        """
        
        gmsh.fltk.initialize()  
        gmsh.fltk.wait(0.1)
        
        for i in range(num):
            gmsh.fltk.run()
            gmsh.fltk.update()
            print(f"Saving the the image {name}_{i}...")
            gmsh.write(str(folder / f"{name}_{i}.png"))

        return
    
    def SaveMSH(self):
        
        """SAVE MSH\n
        This function is responsable for saving the .msh file.
        1. Folder is the the path where the .msh will be saved.
        2. Name is the name of the .msh file"""
        
        way = self.json.parent 
        fullway = way / self.name
        print(f"saving msh file in the path {way}...")
        gmsh.write(str(way / self.name))
        print(f"meshe named '{self.name}' saved sucessfully...")
        return
    
    
    def GenerateMesh(self, vizualization = False, folder = None, name = None):
        
        """GENERATE MESH\n
        The function is responsable for generating the mesh of the reservoir and wellbore.
        2D and 3D. 
        1. vizualization = True: show the mesh in the GMSH GUI
        2. folder = path to save the mesh file
        3. name = name of the mesh file"""
        
        try: 
            mesh.generate(2)
            print("Generating mesh 2D...")
            mesh.generate(3)
            print("Generating mesh 3D...")
            occ.synchronize()
            mesh.removeDuplicateNodes()
            print("Removing duplicate nodes...")
            occ.synchronize()
        
        except Exception as e:
            print(f"Error during mesh generation:\n{e}")
            return -1

        if vizualization == True:
            print("Visualizing mesh...")
            gmsh.fltk.run()
        
        if folder:
            way =str(folder / f"{name}_01.msh")
            print(F"The mesh was saved to :\n{way}")
            gmsh.write(str(folder / f"{name}_01.msh"))

        return     
    
 
    def MakeCoords(self,Xdim, Zdim, num=4, shape="rectangle"):
        
        """MAKE COORDINATES\n
        The function is responsable for creating the points of the reservoir by shape and dimentions.
        The points are created in the XY plane, in the with the center at the origin being in (0,0,0).
        1. Xdim = length of the reservoir in the X direction
        2. Zdim = length of the reservoir in the Z direction
        3. num = number of points to create for the shape
        4. shape = shape of the reservoir, can be "rectangle", "capsule_shape", "ellipse_pts" or "ellipse"
        """
        
        print(f"Creating reservoir coordinates boundary for shape {shape}...")
        
        points = []

        # CAPSULE AND RECTANGLE SHAPE
        if shape == "rectangle" or shape == "capsule_shape":
            # For a reactangle and a capsule shape, there only 4 points required 
            # that makes they strcuture simmilar.
            points = [
                [-Xdim / 2, -Zdim / 2],
                [ Xdim / 2, -Zdim / 2],
                [ Xdim / 2,  Zdim / 2],
                [-Xdim / 2,  Zdim / 2]
            ]

        # CREATE THE ELLIPSE BY A COLLECTION OF POINTS
        elif shape == "ellipse_pts":
            # Ellipse centered at the origin 0,0,0
            a = Xdim / 2
            b = Zdim / 2
            theta = np.linspace(0, 2 * np.pi, num, endpoint=False)

            for t in theta:
                x = a * np.cos(t)
                z = b * np.sin(t)
                points.append([float(x), float(z)])
        
        # ELLIPSE SHAPE WITH A SINGLE POINT
        elif shape == "ellipse":
                x = 0.
                z = 0.
                points.append([float(x), float(z)])
            
        return points

    def Geometry(self):
        
        """GEOMETRY\n
        This function is reponsable for translate the geometry for the code."""
        
        # print(self.shape)
        
        if self.shape["type"] == "rectangle":
            Xdim = self.shape["length"]
            Ydim = self.shape["width"]
            num = 4
                        
        elif self.shape["type"] == "ellipse_pts":
            Xdim = self.shape["length"]
            Ydim = self.shape["width"]
            num = 20
            
        elif self.shape["type"] == "capsule_shape":
            Ydim = self.shape["width"]
            Xdim = self.shape["length"] - Ydim #size corection 
            
            num = 4
        
        elif self.shape["type"] == "ellipse":
            Xdim = self.shape["length"]
            Ydim = self.shape["width"]
            num = 1
        
        else:
            raise ValueError("Invalid shape type. Supported types are 'rectangle', 'capsule_shape' and 'ellipse'.")
        
        points = self.MakeCoords(Xdim, Ydim, num=num, shape=self.shape["type"])        
        
        # self.WriteJson(points)
        
        return points
    
    def WriteJson(self, points):
        """WRITE JSON\n
        This fucntion is responsable for writting and save the boundary coordinates of
        the reservoir in the JSON input file
        1. Points are the generated in the MakeCoords function
        """

        print(f"Updating the JSON file with the reservoir boundaries...")
        
        # Read the file
        with open(self.json, "r") as f:
            data = json.load(f)
            
        # Modify the points
        data["ReservoirData"]["reservoir_points"] = points

        # Write it back
        with open(self.json, "w") as f:
            json.dump(data, f, indent=4)
            

                # for key, value in self.shape.items():
                #     if value == ""
                #     print(f"{key}: {value}")
                
if __name__ == "__main__":
    
    correntpath = Path.Path(__file__).parent.parent / "input/"
    jsonfile = correntpath / "testwellbore 2.json"

    msh = GmsH(jsonfile)
    name = "JSON"
   
    msh.ReadJSON()
    msh.CreateReservoir()
    msh.WellboreGrid()

    msh.ExtrudeSurfaces()
    msh.InsertWellbore()
    msh.GenerateMesh(vizualization = True, folder = correntpath)
    msh.SaveMSH()
    # mesh.save_png(pngfolder, "Bo", num = 1)
